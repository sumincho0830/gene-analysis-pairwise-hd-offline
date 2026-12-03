"""Calculate, package, and publish the shared-HVG CSF reference comparison."""

from __future__ import annotations

import argparse
import json
import os
from pathlib import Path
import shutil

import numpy as np
import pandas as pd
from PIL import Image

from build_final_jaccard_bubble_figure import (
    CELL_ORDER,
    NetworkFiles,
    analyse_network,
    attach_diagnosis_evidence,
    benjamini_hochberg,
)
from build_full_dashboard_offline_release import PLOTLY_CDN_RE
from run_cross_omics_kme_weighted_jaccard import (
    PROTEOMICS_REFERENCE_CONDITION,
    TRANSCRIPT_CONDITION,
    collapse_proteomics_to_gene,
    compare_modules,
    module_weights,
    normalize_gene,
    plot_similarity,
)
from run_transcriptomics_shared_hvg9000 import REFERENCE, STAGE, STRATEGY, THRESHOLD


CODE = Path(__file__).resolve()
WEIGHT = "official_assigned_abs_kME"
EXPERIMENT = Path("experiments/05_cross_omics_module_similarity/after_outlier_removal") / THRESHOLD / STRATEGY / "cell_separate/CSF"
STATUS = "06_kme_module_diagnosis"


def proper_modules(table):
    return table.loc[~table["is_raw_unassigned"] & table[WEIGHT].notna(), "module_color"].drop_duplicates().tolist()


def write_js(path, name, payload):
    path.parent.mkdir(parents=True, exist_ok=True)
    js = json.dumps(payload, ensure_ascii=True, allow_nan=False, separators=(",", ":"))
    path.write_text(f"{name} = {js};\n", encoding="utf-8")


def copy_asset(source, target, vendor):
    target.parent.mkdir(parents=True, exist_ok=True)
    if source.suffix == ".png":
        with Image.open(source) as image:
            image.save(target, "WEBP", lossless=True, method=2, exact=True)
    elif source.suffix == ".html":
        local_script = Path(os.path.relpath(vendor / "plotly.min.js", target.parent)).as_posix()
        text, count = PLOTLY_CDN_RE.subn(
            f'<script charset="utf-8" src="{local_script}"></script>',
            source.read_text(encoding="utf-8"),
        )
        if not count and "Plotly.newPlot(" in text:
            raise ValueError(f"Unexpected Plotly resource in {source}")
        target.write_text(text, encoding="utf-8")
    else:
        shutil.copyfile(source, target)


def export_artifacts(cell_root, cross_root, cell, viewer, vendor):
    packages = [
        ("Feature selection", cell_root / "01_feature_selection", {
            "Variance ranking": "feature_selection.png",
            "Selected HVGs (CSV)": "selected_features.csv",
            "Excluded genes (CSV)": "excluded_features.csv",
            "Selection summary (JSON)": "feature_selection_summary.json",
        }),
    ]
    qc = {
        "Heatmap": "02_data_distribution/heatmap.png",
        "PCA metadata": "02_data_distribution/pca_metadata.png",
        "PCA 3D": "02_data_distribution/pca_3d.png",
        "Interactive PCA 3D": "02_data_distribution/pca_3d_interactive.html",
        "Intensity distribution": "01_descriptive_statistics/intensity_distribution.png",
        "Data summary (CSV)": "01_descriptive_statistics/data_summary.csv",
        "Sample statistics (CSV)": "01_descriptive_statistics/sample_statistics.csv",
        "Gene statistics (CSV)": "01_descriptive_statistics/gene_statistics.csv",
        "Outlier candidates (CSV)": "01_descriptive_statistics/outlier_candidates.csv",
        "PCA scores (CSV)": "02_data_distribution/pca_scores.csv",
    }
    branch = cell_root / "outlier_removal"
    packages.extend([
        ("Before outlier removal", cell_root / "02_before_preprocess", qc),
        ("After outlier removal", branch / "02_before_preprocess", qc),
        ("Preprocess · cut diagnostic", branch / "03_preprocess/01_cut_diagnostic", {
            "Sample dendrogram": "dendrogram_cut_diagnostic.png",
            "Sample distances (CSV)": "sample_distance_metrics.csv",
            "Cut candidates (CSV)": "cut_candidates.csv",
            "Removed features (CSV)": "removed_features.csv",
            "Preprocess summary (JSON)": "preprocess_summary.json",
        }),
        ("After preprocess", branch / "04_after_preprocess", qc),
        ("Find Modules", branch / "05_find_modules" / TRANSCRIPT_CONDITION, {
            "Soft threshold": "figures/soft_threshold.png",
            "Gene dendrogram": "figures/gene_dendrogram_modules.png",
            "Eigengene dendrogram": "figures/module_eigengene_dendrogram.png",
            "Module sizes": "figures/module_sizes.png",
            "Module summary (CSV)": "module_summary.csv",
            "Module assignments (CSV.gz)": "module_assignments.csv.gz",
        }),
        ("Downstream", branch / STATUS / TRANSCRIPT_CONDITION, {
            "Module–diagnosis heatmap": "figures/module_diagnosis_pairwise_hd_heatmap.png",
            "Module–diagnosis statistics (CSV)": "module_diagnosis_pairwise_hd_statistics.csv",
            "Feature kME (CSV.gz)": "feature_module_kme.csv.gz",
        }),
        ("Cross-omics", cross_root, {
            "Jaccard heatmap": "jaccard_heatmap.png",
            "Pair statistics (CSV)": "permutation_statistics.csv",
            "Shared-gene contributions (CSV.gz)": "all_pair_gene_contributions.csv.gz",
        }),
    ])
    stages = {}
    for index, (stage, directory, artifacts) in enumerate(packages):
        stages[stage] = {}
        for label, file in artifacts.items():
            source = directory / file
            if not source.is_file():
                print(f"{cell}: unavailable {source.name}", flush=True)
                continue
            name = source.with_suffix(".webp").name if source.suffix == ".png" else source.name
            relative = Path("files") / cell / str(index) / name
            copy_asset(source, viewer / relative, vendor)
            stages[stage][label] = relative.as_posix()
    return stages


def signed_kme_payload(rna, protein, rna_order, protein_order):
    # Use the same representative PROBEID as the similarity calculation.
    rna = rna.loc[rna["gene_symbol"].notna()].copy()
    rna["assignment"] = rna["module_color"].where(~rna["is_raw_unassigned"], "")
    protein_cols = ["kME" + name for name in protein_order]
    rna_cols = ["kME" + name for name in rna_order]
    joined = rna[["gene_symbol", "assignment", *rna_cols]].merge(
        protein[["gene_symbol", "module_color", *protein_cols]].rename(
            columns={name: f"protein_{name}" for name in protein_cols}
        ),
        on="gene_symbol", validate="one_to_one",
    )
    kme_columns = [*rna_cols, *(f"protein_{name}" for name in protein_cols)]
    joined = joined.astype(object).where(pd.notna(joined), None)
    return {
        "rnaModules": rna_order,
        "proteinModules": protein_order,
        "genes": joined[["gene_symbol", "assignment", "module_color", *kme_columns]].values.tolist(),
    }


def calculate(run_root, dashboard):
    viewer = dashboard / "shared-hvg"
    vendor = dashboard / "assets/vendor"
    if not (vendor / "plotly.min.js").is_file():
        raise FileNotFoundError(vendor / "plotly.min.js")
    stage = run_root / STAGE / THRESHOLD / STRATEGY
    registry = pd.read_csv(stage / "network_summary.csv").set_index("cell_type")
    reference = pd.read_csv(run_root / REFERENCE)
    if set(registry.index) != set(reference["cell_type"]):
        raise ValueError("Shared-HVG networks differ from the reference comparison.")
    protein_path = run_root / f"experiments/01_batch_corrected/proteomics/{STATUS}/CSF" / PROTEOMICS_REFERENCE_CONDITION
    protein_source = pd.read_csv(protein_path / "feature_module_kme.csv.gz", dtype={"PROBEID": str})
    protein, protein_universe, _ = collapse_proteomics_to_gene(protein_source)
    protein["is_raw_unassigned"] = False
    protein_order = proper_modules(protein_source)
    protein_plot = protein.merge(
        protein_source[["PROBEID", *["kME" + name for name in protein_order]]],
        on="PROBEID", validate="one_to_one",
    )
    paths, results, metadata = {}, [], {}
    for cell in CELL_ORDER:
        if cell not in registry.index:
            continue
        row = registry.loc[cell]
        cross_root = run_root / EXPERIMENT / cell
        cross_root.mkdir(parents=True, exist_ok=True)
        cell_root = stage / "cell_separate/CSF" / cell
        diagnosis = cell_root / "outlier_removal" / STATUS / TRANSCRIPT_CONDITION
        rna_path = diagnosis / "feature_module_kme.csv.gz"
        rna = pd.read_csv(rna_path)
        rna["gene_symbol"] = rna["gene_id"].map(normalize_gene)
        common = set(rna["gene_symbol"].dropna()) & protein_universe
        rna_order = proper_modules(rna)
        left, n_left = module_weights(rna, "gene_symbol", WEIGHT, common, rna_order)
        right, n_right = module_weights(protein, "gene_symbol", WEIGHT, common, protein_order)
        pairs, contributions = compare_modules(left, right, n_left, n_right, len(common))
        pair_path = cross_root / "module_pair_similarity.csv"
        contribution_path = cross_root / "all_pair_gene_contributions.csv.gz"
        pairs.to_csv(pair_path, index=False)
        contributions.to_csv(contribution_path, index=False, compression={"method": "gzip", "mtime": 0})
        network = NetworkFiles(
            record_id=f"transcriptomics_variance::{THRESHOLD}::{STRATEGY}::cell_separate::CSF::{cell}",
            threshold=THRESHOLD, cell_type=cell, rna_kme=rna_path,
            pair_table=pair_path, contribution_table=contribution_path,
            diagnosis_table=diagnosis / "module_diagnosis_pairwise_hd_statistics.csv",
        )
        paths[(THRESHOLD, cell)] = network
        seeds = reference.loc[reference["cell_type"].eq(cell), ["permutation_seed", "permutations"]].drop_duplicates()
        seed, permutations = (int(value) for value in seeds.to_numpy().reshape(2))
        print(f"{cell}: {len(pairs)} module pairs, {permutations:,} permutations", flush=True)
        results.append(analyse_network(
            network, protein, protein_universe, protein_order, permutations=permutations, seed=seed,
        ))
        metadata[cell] = {
            "samples": int(row["samples"]), "features": int(row["genes"]),
            "modules": len(rna_order), "commonGenes": len(common),
            "matrix": f"genes/{cell}.js",
        }
        write_js(viewer / metadata[cell]["matrix"], f"window.SHARED_HVG_GENES[{json.dumps(cell)}]",
                 signed_kme_payload(rna, protein_plot, rna_order, protein_order))

    table = pd.concat(results, ignore_index=True)
    table["bh_fdr_q_within_figure"] = benjamini_hochberg(table["permutation_p_value"].to_numpy())
    for label, level in (("0p05", .05), ("0p10", .10), ("0p25", .25)):
        table[f"similarity_q_le_{label}"] = table["bh_fdr_q_within_figure"].le(level)
    cross_parent = run_root / EXPERIMENT
    csv_path = cross_parent / "permutation_statistics.csv"
    table.to_csv(csv_path, index=False)
    viewer.mkdir(parents=True, exist_ok=True)
    shutil.copyfile(csv_path, viewer / "permutation_statistics.csv")
    shutil.copyfile(stage / "shared_feature_selection.csv", viewer / "shared_feature_selection.csv")
    evidence = attach_diagnosis_evidence(
        table, paths, protein_path / "module_diagnosis_pairwise_hd_statistics.csv",
    )
    evidence.to_csv(cross_parent / "module_pair_diagnosis_evidence.csv", index=False)
    evidence_values = ["cell_type", "transcript_module", "proteomics_module", "contrast",
                       "rna_point_biserial_r", "rna_diagnosis_q", "protein_point_biserial_r", "protein_diagnosis_q"]
    print("Packaging QC and network artifacts", flush=True)
    for cell, frame in table.groupby("cell_type", sort=False):
        cross_root = cross_parent / cell
        frame.to_csv(cross_root / "permutation_statistics.csv", index=False)
        plot_similarity(frame, cross_root / "jaccard_heatmap.png", title=f"{cell} · shared HVG 9,000",
                        subtitle="CSF RNA × CSF protein · ComBat v1 · minimum 10 cells",
                        global_vmax=float(table["kme_weighted_jaccard"].max()))
        metadata[cell]["artifacts"] = export_artifacts(
            stage / "cell_separate/CSF" / cell, cross_root, cell, viewer, vendor,
        )
    columns = ["cell_type", "transcript_module", "proteomics_module", "kme_weighted_jaccard",
               "permutation_p_value", "bh_fdr_q_within_figure", "shared_genes"]
    table[columns].to_json(cross_parent / "pair_summary.json", orient="records", double_precision=15)
    pooled = json.loads((stage / "shared_feature_selection_summary.json").read_text(encoding="utf-8"))
    write_js(viewer / "data.js", "window.SHARED_HVG_DATA", {
        "cells": metadata, "pairs": json.loads(table[columns].to_json(orient="values", double_precision=15)),
        "proteinModules": protein_order, "pooledProfiles": pooled["pooled_rows"],
        "diagnosis": json.loads(evidence[evidence_values].to_json(orient="values", double_precision=15)),
    })
    shutil.copyfile(CODE.with_name("shared_hvg9000_dashboard.html"), viewer / "index.html")
    shutil.copyfile(CODE.with_name("shared_hvg9000_viewer.js"), viewer / "viewer.js")
    print(f"Completed {len(metadata)} cell types and {len(table):,} pair tests.", flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--run-root", type=Path, default=CODE.parents[2])
    parser.add_argument("--dashboard-root", required=True, type=Path)
    args = parser.parse_args()
    calculate(args.run_root.resolve(), args.dashboard_root.resolve())
