"""Run the CSF networks on one pooled, shared HVG-9000 selection."""

from __future__ import annotations

import argparse
from concurrent.futures import ProcessPoolExecutor, as_completed
from pathlib import Path
from types import SimpleNamespace

import numpy as np
import pandas as pd

import run_transcriptomics_outlier_removed_diagnostic as outliers
import run_transcriptomics_outlier_removed_find_modules as modules
import run_transcriptomics_outlier_removed_module_diagnosis as diagnosis
from pipeline_provenance import write_run_manifest
from run_transcriptomics_stage1 import PipelineConfig
from run_transcriptomics_variance_filtered import (
    feature_metrics,
    load_networks,
    network_metadata,
    safe_write_json,
    select_features,
    write_feature_outputs,
    write_matrix_gz,
)
from transcriptomics_qc import build_source_cohort_map, read_expression_matrix, write_qc_outputs


STRATEGY = "04_hvg_shared_top9000"
THRESHOLD = "threshold_10_cells"
REFERENCE = "manuscript/combat_v1_10_cells_hvg9000_after_outlier_permutation_scatter_statistics.csv"
STAGE = Path("experiments/04_variance_filtered/transcriptomics")
CODE = Path(__file__).resolve()


def analysis_networks(config: PipelineConfig):
    reference = pd.read_csv(config.run_root / REFERENCE, usecols=["cell_type"])
    cell_types = set(reference["cell_type"])
    networks = [
        network
        for network in load_networks(config, [STRATEGY])
        if network.threshold == THRESHOLD
        and network.mode == "cell_separate"
        and network.specimen == "CSF"
        and network.cell_type in cell_types
    ]
    if {network.cell_type for network in networks} != cell_types:
        raise ValueError("The shared-HVG networks do not match the reference cell types.")
    return sorted(networks, key=lambda network: network.cell_type)


def common_selection(config: PipelineConfig, networks):
    matrices = {network.cell_type: read_expression_matrix(network.source_path) for network in networks}
    column_order = next(iter(matrices.values())).columns
    if any(not matrix.columns.equals(column_order) for matrix in matrices.values()):
        raise ValueError("Gene-filtered inputs must have the same ordered gene IDs.")
    pooled = pd.concat(matrices, names=["cell_type", "sample_id"])
    if not np.isfinite(pooled.to_numpy()).all():
        raise ValueError("The pooled matrix contains non-finite input values.")
    variance, mad = feature_metrics(pooled)
    table, selected, details = select_features(
        networks[0], "02_hvg_top9000", pooled, variance, mad, {}, {},
    )
    if len(selected) != 9000 or not pooled.index.is_unique:
        raise ValueError("Invalid pooled matrix or common HVG selection.")
    summary = {
        **details,
        "strategy": STRATEGY,
        "batch_correction": "combat_v1_cell_diagnosis",
        "threshold": THRESHOLD,
        "specimen": "CSF",
        "pooled_rows": len(pooled),
        "pooled_rows_by_cell_type": {name: len(matrix) for name, matrix in matrices.items()},
        "ranking": "Pooled specimen-cell-type rows, weighted equally; population variance ddof=0",
        "selection_timing": "Before confirmed outlier removal, as in the cell-type-specific reference",
        "scope": "Cell types included in the primary CSF module comparison",
    }
    root = config.run_root / STAGE / THRESHOLD / STRATEGY
    root.mkdir(parents=True, exist_ok=True)
    selection_path = root / "shared_feature_selection.csv"
    summary_path = root / "shared_feature_selection_summary.json"
    table.sort_values("variance_rank").to_csv(selection_path, index=False)
    safe_write_json(summary_path, summary)
    write_run_manifest(
        root / "run_manifest.json", pipeline_name="transcriptomics_shared_hvg_selection",
        run_root=config.run_root, parameters=summary,
        generation_rules={"network_input": "Same ordered 9,000 selected genes in every network"},
        input_paths=[config.run_root / REFERENCE, *(network.source_path for network in networks)],
        output_paths=[selection_path, summary_path],
        code_paths=[CODE, CODE.with_name("run_transcriptomics_variance_filtered.py")],
        packages=("numpy", "pandas"),
    )
    return table, selected, summary


def run_qc(config, network, table, selected, details, clinical, cohort_map):
    source = read_expression_matrix(network.source_path)
    matrix, feature_paths = write_feature_outputs(network, STRATEGY, source, table, selected, details)
    metadata = network_metadata(network, matrix, clinical, cohort_map)
    label = f"{network.cell_type} · CSF · shared 9,000 HVGs"
    before = write_qc_outputs(
        matrix, metadata, network.output_root / "02_before_preprocess",
        title=f"{label}: before outlier removal", include_plotlyjs="cdn",
    )
    excluded = outliers.exclusion_table(matrix, metadata)
    remove = matrix.index.astype(str).map(outliers.excluded_subject).notna()
    retained, retained_metadata = matrix.loc[~remove], metadata.loc[~remove]
    branch = network.output_root / "outlier_removal"
    selection = branch / "01_sample_selection"
    selection.mkdir(parents=True, exist_ok=True)
    excluded_path, retained_path = selection / "excluded_samples.csv", selection / "retained_samples.csv"
    excluded.to_csv(excluded_path, index=False)
    retained_metadata.reset_index(drop=True).to_csv(retained_path, index=False)
    matrix_path = selection / "matrix_after_outlier_removal.csv.gz"
    write_matrix_gz(retained, matrix_path)
    summary_path = selection / "selection_summary.json"
    safe_write_json(summary_path, {
        "status": "complete", "excluded_subjects": list(outliers.EXCLUDED_SUBJECTS),
        "input_rows": len(matrix), "rows_removed": int(remove.sum()),
        "rows_after_removal": len(retained), "genes_unchanged": retained.shape[1],
    })
    after_removal = write_qc_outputs(
        retained, retained_metadata, branch / "02_before_preprocess",
        title=f"{label}: after outlier removal", include_plotlyjs="cdn",
    )
    _, diagnostics = outliers.run_diagnostic(network, STRATEGY, retained, retained_metadata, matrix_path)
    after = outliers.write_after_preprocess_qc(
        config, network, STRATEGY, clinical, cohort_map, resume=False,
    )
    write_run_manifest(
        branch / "run_manifest.json", pipeline_name="transcriptomics_shared_hvg_qc",
        run_root=config.run_root, parameters={"cell_type": network.cell_type, "strategy": STRATEGY},
        generation_rules={"sample_cut": "inf", "confirmed_exclusions": list(outliers.EXCLUDED_SUBJECTS)},
        input_paths=[network.source_path, config.clinical_path],
        output_paths=[*feature_paths, *before.paths, excluded_path, retained_path, matrix_path,
                      summary_path, *after_removal.paths, *diagnostics, *after],
        code_paths=[CODE, CODE.with_name("run_transcriptomics_outlier_removed_diagnostic.py")],
        packages=("numpy", "pandas", "PyWGCNA"),
    )


def process_one(run_root, network, table, selected, details):
    config = PipelineConfig(run_root=run_root)
    clinical = pd.read_csv(config.clinical_path)
    cohort_map = build_source_cohort_map(run_root)
    print(f"{network.cell_type}: QC and preprocess", flush=True)
    if not (network.output_root / "outlier_removal/run_manifest.json").is_file():
        run_qc(config, network, table, selected, details, clinical, cohort_map)
    print(f"{network.cell_type}: findModules", flush=True)
    result = modules.process_network(run_root, config, network, STRATEGY, clinical, cohort_map)
    if result["status"] != "complete_findModules":
        raise ValueError(f"{network.cell_type}: {result}")
    print(f"{network.cell_type}: kME and diagnosis", flush=True)
    stats = diagnosis.process(run_root, run_root / STAGE, SimpleNamespace(**result), overwrite=False)
    return {**result, "diagnosis": stats}


def run(run_root, workers):
    config = PipelineConfig(run_root=run_root)
    networks = analysis_networks(config)
    table, selected, details = common_selection(config, networks)
    print(f"Shared selection: {len(selected)} genes, {details['pooled_rows']} profiles, {len(networks)} cell types", flush=True)
    results = {}
    failures = {}
    with ProcessPoolExecutor(max_workers=workers) as pool:
        futures = {
            pool.submit(process_one, run_root, network, table, selected, details): network.cell_type
            for network in networks
        }
        for future in as_completed(futures):
            name = futures[future]
            try:
                results[name] = future.result()
                print(f"{name}: finished", flush=True)
            except Exception as error:
                failures[name] = repr(error)
                print(f"{name}: {error}", flush=True)
    root = run_root / STAGE / THRESHOLD / STRATEGY
    safe_write_json(root / "network_summary.json", {"networks": results, "failures": failures})
    if failures:
        raise RuntimeError(f"Shared-HVG network failures: {failures}")
    pd.DataFrame(results.values()).drop(columns="diagnosis").to_csv(root / "network_summary.csv", index=False)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--run-root", type=Path, default=CODE.parents[2])
    parser.add_argument("--workers", type=int, default=5)
    args = parser.parse_args()
    run(args.run_root.resolve(), args.workers)
