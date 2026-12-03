"""Plot signed kME for the four module pairs featured in the CSF manuscript."""

from base64 import b64encode
from pathlib import Path
import shutil

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
import numpy as np
import pandas as pd

from run_cross_omics_kme_weighted_jaccard import normalize_gene, weighted_jaccard


ROOT = Path(__file__).resolve().parents[2]
EXPERIMENTS = ROOT / "experiments"
OUTPUT = ROOT / "manuscript" / "csf_signed_kme_scatter"
DASHBOARD_ASSETS = ROOT / "dashboard/figures/final_jaccard/signed_kme"
PROTEIN_ROOT = EXPERIMENTS / "01_batch_corrected/proteomics/06_kme_module_diagnosis/CSF/04_ds3_mms30_med0p10"
RNA_ROOT = EXPERIMENTS / "04_variance_filtered/transcriptomics/threshold_10_cells/02_hvg_top9000/cell_separate/CSF"
RNA_RESULT = Path("outlier_removal/06_kme_module_diagnosis/01_default_ds2_mms50_med0p20/feature_module_kme.csv.gz")
PROTEIN_MAP = EXPERIMENTS / "05_cross_omics_module_similarity/00_shared/proteomics_gene_collapse/CSF_representative_gene_modules.csv.gz"
STATISTICS = ROOT / "manuscript/combat_v1_10_cells_hvg9000_after_outlier_permutation_scatter_statistics.csv"
DIAGNOSIS_FILE = "module_diagnosis_pairwise_hd_statistics.csv"

PANELS = (
    ("cDCs", "cDCs", "whitesmoke", "red", ["NMOSD"], {
        "HNRNPDL": (0.40, 0.995), "HSP90AB1": (0.79, 0.975),
        "GLIPR2": (0.91, 0.82), "VIM": (0.45, 0.79),
        "PCBD1": (0.34, 0.65), "FBP1": (0.34, 0.51),
        "G3BP2": (0.88, 0.42), "MAPKAPK3": (0.45, 0.225), "PSMB9": (0.25, 0.36),
    }),
    ("Macrophages", "Macrophages", "orangered", "lightcoral", ["NMOSD"], {
        "TP53I3": (0.63, 0.91), "CSRP1": (0.88, 0.77),
    }),
    ("NK_cell", "NK cell", "chocolate", "darkred", ["MS", "NMOSD"], {
        "ZAP70": (0.17, 0.97), "IL2RB": (0.56, 0.70),
        "LCMT1": (0.34, 0.51), "MYCBP": (0.87, 0.65),
    }),
    ("Macrophages", "Macrophages", "mistyrose", "firebrick", ["MS", "MOGAD", "NMOSD"], {
        "SHC1": (-0.50, 0.76), "CD300LB": (0.07, 0.83),
        "SENP7": (0.32, 0.97), "IRAK4": (0.66, 0.99),
        "IL4R": (0.88, 0.90), "NHEJ1": (0.38, 0.80),
        "MACO1": (0.91, 0.75), "EPS15L1": (0.14, 0.45),
        "S100Z": (0.87, 0.445), "LOXL2": (0.36, 0.205),
    }),
)

POINT_STYLES = {
    "RNA module only": ("#8D2876", "o", .68),
    "Protein module only": ("#3578B4", "o", .68),
    "Shared module member": ("#DD6024", "^", 1),
}
PANEL_BACKGROUND = "#F8FAFC"


def diagnosis_annotation(rna, rna_module, protein, protein_module, diseases):
    rows = [
        table.loc[table.module_color.eq(module)].set_index("target_diagnosis").loc[diseases]
        for table, module in ((rna, rna_module), (protein, protein_module))
    ]
    signs = np.sign(np.concatenate([row.point_biserial_r.to_numpy() for row in rows]))
    if not (signs == 1).all() and not (signs == -1).all():
        raise ValueError(f"Displayed contrasts do not share a direction for {rna_module} × {protein_module}: {diseases}")
    direction = "up" if signs[0] > 0 else "down"
    supported = (
        rows[0].inference_ready & rows[1].inference_ready
        & rows[0].p_value_two_sided.lt(.05) & rows[1].p_value_two_sided.lt(.05)
    )
    if len(diseases) == 1:
        star = "*" if supported.iloc[0] else ""
        return f"{diseases[0]} {direction}{star}"
    if len(diseases) == 3:
        stars = "/".join(f"{disease}*" for disease in supported.index[supported])
        suffix = f" ({stars})" if stars else ""
        return f"All {direction}{suffix}"
    labels = "/".join(disease + ("*" if supported[disease] else "") for disease in diseases)
    return f"{labels} {direction}"


def panel_data(cell, rna_module, protein_module, protein, rna, stat):
    protein_scores = protein[["gene_symbol", "PROBEID", "module_color", f"kME{protein_module}"]].rename(
        columns={"module_color": "protein_assignment", f"kME{protein_module}": "protein_signed_kME"})
    rna_scores = rna[["gene_symbol", "module_color", "is_raw_unassigned", f"kME{rna_module}"]].rename(
        columns={"module_color": "rna_assignment", f"kME{rna_module}": "rna_signed_kME"})
    joined = protein_scores.merge(rna_scores, on="gene_symbol", validate="one_to_one")
    in_protein = joined.protein_assignment.eq(protein_module)
    in_rna = joined.rna_assignment.eq(rna_module) & ~joined.is_raw_unassigned
    points = joined.loc[in_rna | in_protein].copy()
    if not np.isfinite(points[["protein_signed_kME", "rna_signed_kME"]]).to_numpy().all():
        raise ValueError(f"Missing signed kME among members of {cell} {rna_module} × {protein_module}")
    points["membership"] = np.where(
        (in_rna & in_protein).loc[points.index], "Shared module member",
        np.where(in_rna.loc[points.index], "RNA module only", "Protein module only"),
    )

    rna_weights = joined.loc[in_rna].set_index("gene_symbol").rna_signed_kME.abs().to_dict()
    protein_weights = joined.loc[in_protein].set_index("gene_symbol").protein_signed_kME.abs().to_dict()
    similarity, _, shared, _, _, _ = weighted_jaccard(rna_weights, protein_weights)
    if (
        (len(rna_weights), len(protein_weights), shared)
        != (stat.transcript_module_genes_in_common, stat.proteomics_module_genes_in_common, stat.shared_genes)
        or not np.isclose(similarity, stat.kme_weighted_jaccard, rtol=0, atol=1e-12)
    ):
        raise ValueError(f"Plotted membership does not reproduce the saved overlap for {cell} {rna_module} × {protein_module}")
    return points


def main():
    statistics = pd.read_csv(STATISTICS).set_index(["cell_type", "transcript_module", "proteomics_module"])
    probes = pd.read_csv(PROTEIN_ROOT / "feature_module_kme.csv.gz", dtype={"PROBEID": str})
    mapping = pd.read_csv(PROTEIN_MAP, usecols=["gene_symbol", "PROBEID"], dtype={"PROBEID": str})
    protein = mapping.merge(probes, on="PROBEID", validate="one_to_one")
    protein_diagnosis = pd.read_csv(PROTEIN_ROOT / DIAGNOSIS_FILE)
    rna_tables = {}
    rna_diagnosis = {}
    for cell in dict.fromkeys(panel[0] for panel in PANELS):
        source = RNA_ROOT / cell / RNA_RESULT
        rna = pd.read_csv(source)
        rna["gene_symbol"] = rna.gene_id.map(normalize_gene)
        rna_tables[cell] = rna
        rna_diagnosis[cell] = pd.read_csv(source.with_name(DIAGNOSIS_FILE))

    plt.rcParams.update({
        "font.family": ["Arial", "DejaVu Sans"], "font.size": 9, "text.color": "#1F2B3A",
        "axes.labelcolor": "#1F2B3A", "xtick.color": "#35465C", "ytick.color": "#35465C",
        "svg.fonttype": "none", "pdf.fonttype": 42,
    })
    fig, axes = plt.subplots(1, 4, figsize=(15.3, 4.12), sharex=True, sharey=True)
    fig.subplots_adjust(left=.061, right=.99, bottom=.224, top=.875, wspace=.095)

    exported = []
    for panel_index, (ax, (cell, display, rna_module, protein_module, diseases, labels)) in enumerate(zip(axes, PANELS)):
        tag = "abcd"[panel_index]
        stat = statistics.loc[(cell, rna_module, protein_module)]
        points = panel_data(cell, rna_module, protein_module, protein, rna_tables[cell], stat)
        diagnosis = diagnosis_annotation(rna_diagnosis[cell], rna_module, protein_diagnosis, protein_module, diseases)
        ax.set_facecolor(PANEL_BACKGROUND)
        ax.set_axisbelow(True)
        ax.grid(color="#E5EBF1", linewidth=.55)
        ax.axhline(0, color="#869AB1", linewidth=.75, zorder=1)
        ax.axvline(0, color="#869AB1", linewidth=.75, zorder=1)
        for spine in ax.spines.values():
            spine.set_color("#CCD7E2")
            spine.set_linewidth(.8)
        for category, (color, marker, opacity) in POINT_STYLES.items():
            selected = points.loc[points.membership.eq(category)]
            shared = category == "Shared module member"
            ax.scatter(selected.protein_signed_kME, selected.rna_signed_kME,
                       s=31 if shared else 7.5, c=color, marker=marker, alpha=opacity,
                       linewidths=.85 if shared else 0, edgecolors="white" if shared else "none",
                       zorder=4 if shared else 2)
        shared_points = points.loc[points.membership.eq("Shared module member")].set_index("gene_symbol")
        for gene, position in labels.items():
            item = shared_points.loc[gene]
            ax.annotate(gene, (item.protein_signed_kME, item.rna_signed_kME), xytext=position,
                        ha="center", va="center", fontsize=7.2,
                        bbox={"facecolor": PANEL_BACKGROUND, "edgecolor": "none", "alpha": .9, "pad": .5},
                        arrowprops={"arrowstyle": "-", "color": "#758396", "linewidth": .65,
                                    "shrinkA": 1.5, "shrinkB": 3.0}, zorder=5)
        direction = diagnosis.split(" (", 1)[0].replace("*", "")
        ax.text(.5, 1.105, f"{display} {rna_module} × {protein_module}", transform=ax.transAxes,
                ha="center", fontweight="bold", fontsize=9.5)
        ax.text(.5, 1.041, f"$J_w$ = {stat.kme_weighted_jaccard:.3f}  |  "
                f"$P_{{perm}}$ = {stat.permutation_p_value:.4f} ({direction})",
                transform=ax.transAxes, ha="center", fontsize=8.4, color="#536274")
        ax.tick_params(length=3, width=.65, labelsize=8)
        ax.set(xlim=(-.70, 1.04), ylim=(-.60, 1.07), xticks=[-.5, 0, .5, 1],
               yticks=[-.5, 0, .5, 1])
        points["panel"] = tag
        points["cell_type"] = cell
        points["rna_module"] = rna_module
        points["protein_module"] = protein_module
        points["labeled"] = points.gene_symbol.isin(labels)
        points["kme_weighted_jaccard"] = stat.kme_weighted_jaccard
        points["permutation_p_value"] = stat.permutation_p_value
        points["bh_fdr_q_within_figure"] = stat.bh_fdr_q_within_figure
        points["diagnosis_annotation"] = diagnosis
        exported.append(points)
        print(f"{tag}: {len(points)} points, {len(shared_points)} shared")

    axes[0].set_ylabel("RNA signed kME (cell-type pseudobulk)", fontweight="bold", labelpad=9)
    fig.supxlabel("Protein signed kME (CSF proteome)", x=.526, y=.121, fontsize=9, fontweight="bold")
    legend_labels = ("Shared module member", "Protein module only", "RNA module only")
    handles = []
    for label in legend_labels:
        color, marker, opacity = POINT_STYLES[label]
        handles.append(Line2D([], [], linestyle="none", marker=marker, markersize=5,
                              markerfacecolor=color, markeredgecolor="none", alpha=opacity, label=label))
    fig.legend(handles=handles, loc="lower center", bbox_to_anchor=(.526, .021),
               ncols=3, frameon=False, fontsize=8.4, columnspacing=2.3, handletextpad=.45)

    OUTPUT.mkdir(parents=True, exist_ok=True)
    for extension in ("svg", "png", "pdf"):
        fig.savefig(OUTPUT / f"csf_signed_kme_scatter.{extension}", dpi=300, facecolor="white")
    plt.close(fig)
    DASHBOARD_ASSETS.mkdir(parents=True, exist_ok=True)
    for extension in ("svg", "pdf"):
        name = f"csf_signed_kme_scatter.{extension}"
        shutil.copyfile(OUTPUT / name, DASHBOARD_ASSETS / name)
    # A local script can load from file:// even when the iframe cannot fetch a PDF.
    pdf_data = b64encode((OUTPUT / "csf_signed_kme_scatter.pdf").read_bytes()).decode("ascii")
    (DASHBOARD_ASSETS / "viewer-pdf.js").write_text(
        f'window.SIGNED_KME_PDF = "{pdf_data}";\n', encoding="ascii",
    )
    pd.concat(exported, ignore_index=True)[[
        "panel", "cell_type", "rna_module", "protein_module", "gene_symbol", "PROBEID",
        "membership", "rna_assignment", "protein_assignment", "is_raw_unassigned",
        "protein_signed_kME", "rna_signed_kME", "labeled", "kme_weighted_jaccard",
        "permutation_p_value", "bh_fdr_q_within_figure", "diagnosis_annotation",
    ]].to_csv(OUTPUT / "csf_signed_kme_scatter_source_data.csv", index=False)


if __name__ == "__main__":
    main()
