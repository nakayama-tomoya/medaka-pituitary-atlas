"""P03: Cell Browser の設定ファイルを書き、cbBuild で静的サイトを作る。
usage: python3 P03_build_cellbrowser.py <portal_dir> <zenodo_upload_dir>
  入力: <portal>/cb_input/{rna,atac,motif}（P01）, <portal>/ref/gene_info.tsv（P02b）, <portal>/config/celltypes.tsv,
        <zenodo_upload>/celltype_marker_genes.csv, celltype_DAR.csv, celltype_motif_enrichment.csv（論文と同じマーカー表）
  出力: <portal>/site/cells/
"""
import sys, os, subprocess, gzip
import pandas as pd

P = os.path.abspath(sys.argv[1]); Z = os.path.abspath(sys.argv[2])
CB = os.path.join(P, "cb_input")
SITE = os.path.join(P, "site", "cells")
os.makedirs(SITE, exist_ok=True)
CT = pd.read_csv(os.path.join(P, "config", "celltypes.tsv"), sep="\t")
GI = pd.read_csv(os.path.join(P, "ref", "gene_info.tsv"), sep="\t", keep_default_na=False)

TITLE = "Adult female medaka pituitary single-nucleus multiome (RNA + ATAC)"
ABSTRACT = (
    "Single-nucleus multiome (10x Genomics Chromium Single Cell Multiome ATAC + Gene Expression) of the pituitary "
    "of adult female medaka (Oryzias latipes). Pituitaries from 30 sexually mature females kept under long-day "
    "conditions (16 h light/8 h dark, 26 °C) were pooled and sampled at ZT3.5–4.3. After quality control the dataset "
    "contains 6,357 nuclei assigned to 24 cell populations, covering all hormone-producing cell types. This browser "
    "shows gene expression, chromatin accessibility at 75,140 MACS3 peaks, and chromVAR transcription-factor motif "
    "activity for the same nuclei."
)
METHODS = (
    "Reads were processed with Cell Ranger ARC 2.0.2 against NCBI RefSeq GCF_002234675.1 (ASM223467v1) using a "
    "modified NCBI annotation. Ambient RNA was removed with SoupX (rho = 0.041) and doublets with scDblFinder. "
    "RNA QC: 500–10,000 UMI, ≥300 genes; ATAC QC: ≥200 fragments in peaks, TSS enrichment ≥2, nucleosome "
    "signal <2. Peaks were called with MACS3 per preliminary cluster (Signac CallPeaks). RNA was normalised with "
    "SCTransform v2 and ATAC with TF-IDF/LSI (components 2–30); modalities were integrated by WNN (Seurat 5.5.1, "
    "Signac 1.16.0). Motif activity: chromVAR with JASPAR2024 CORE vertebrates non-redundant (879 motifs). "
    "Marker tables are those deposited in Zenodo (doi:10.5281/zenodo.23939923). Chromosome names chr1–chr24 "
    "correspond to RefSeq NC_019859.2–NC_019882.2."
)
DATA_ACCESS = ("Raw reads: DDBJ Sequence Read Archive DRA015355 (BioProject PRJDB14968). "
               "Processed data and the analysed Seurat/Signac object: Zenodo doi:10.5281/zenodo.23939923 (CC BY 4.0).")
COMMON_META_DESC = [
    ("cell_type", "Cell population (24 populations, as in the paper)"),
    ("group", "Group used in the paper figures: Pit1, SF1, Tpit, phod1+, lhx3+ NH, Non-endocrine"),
    ("WNN_cluster_res1", "WNN clustering at resolution 1.0 (SLM)"),
    ("Siddique2021_label", "Label transferred from Siddique et al. 2021 Sci Data (GSE162787) medaka pituitary scRNA-seq"),
    ("Siddique2021_score", "Prediction score of the transferred label"),
    ("RNA_UMI", "RNA UMIs per nucleus"),
    ("RNA_genes", "Genes detected per nucleus"),
    ("ATAC_fragments_in_peaks", "ATAC fragments overlapping MACS3 peaks"),
    ("TSS_enrichment", "ATAC TSS enrichment score (Signac)"),
    ("nucleosome_signal", "ATAC nucleosome signal (Signac)"),
    ("FRiP", "Fraction of ATAC fragments in MACS3 peaks"),
    ("WNN_RNA_weight", "WNN modality weight for RNA"),
]
COORDS = [
    {"file": "umap_wnn.coords.tsv", "shortLabel": "UMAP (WNN: RNA + ATAC)"},
    {"file": "umap_rna.coords.tsv", "shortLabel": "UMAP (RNA only)"},
    {"file": "umap_atac.coords.tsv", "shortLabel": "UMAP (ATAC only)"},
]

# ---- 遺伝子の表示名: 論文で使う呼び名がある LOC 遺伝子はその名前で（ID は LOC のまま） ----
alias = {r.feature_name: r.paper_name for r in GI.itertuples() if r.paper_name}
prod = dict(zip(GI.feature_name, GI["product"]))
f = os.path.join(CB, "rna", "features.tsv.gz")
feat = pd.read_csv(f, sep="\t", header=None)
feat[1] = [alias.get(x, x) for x in feat[0]]
assert not feat[1].duplicated().any()
feat.to_csv(f, sep="\t", header=False, index=False, compression="gzip")

def disp(g):
    return f"{alias[g]} ({g})" if g in alias else g

# ---- マーカー表（Zenodo と同じ。Cell Browser は 3 列目を数値の score として読む） ----
mk = pd.read_csv(os.path.join(Z, "celltype_marker_genes.csv"))
mk["symbol"] = [alias.get(g, g) for g in mk.gene]
mk = mk.sort_values(["celltype", "p_val_adj", "avg_log2FC"], ascending=[True, True, False])
mk[["celltype", "gene", "avg_log2FC", "p_val_adj", "pct_in", "pct_out", "symbol", "product"]].rename(
    columns={"celltype": "cluster"}).to_csv(os.path.join(CB, "rna", "markers.tsv"), sep="\t", index=False)
dar = pd.read_csv(os.path.join(Z, "celltype_DAR.csv"))
dar["peak"] = dar.peak.str.replace(r"^(chr[^-]+)-", r"\1:", regex=True)
dar["nearest_gene"] = [disp(g) for g in dar.nearest_gene.fillna("")]
dar = dar.sort_values(["celltype", "p_val_adj", "avg_log2FC"], ascending=[True, True, False])
dar[["celltype", "peak", "avg_log2FC", "p_val_adj", "pct_in", "pct_out", "nearest_gene", "distance_to_nearest_gene"]].rename(
    columns={"celltype": "cluster"}).to_csv(os.path.join(CB, "atac", "markers.tsv"), sep="\t", index=False)
me = pd.read_csv(os.path.join(Z, "celltype_motif_enrichment.csv"))
me = me.sort_values(["celltype", "p_val_adj", "mean_z_difference"], ascending=[True, True, False])
me[["celltype", "motif_id", "mean_z_difference", "p_val_adj"]].rename(columns={"celltype": "cluster"}).to_csv(
    os.path.join(CB, "motif", "markers.tsv"), sep="\t", index=False)

# ---- 主要遺伝子（論文の表 22 と同じ呼び名） ----
QUICK_RNA = [(g, f"{prod.get(g, '')}" + (f" ({g})" if g in alias else "")) for g in
             ["LOC101172582", "LOC101171460", "LOC100049402", "LOC101171658", "LOC105354380", "cga", "lhb", "fshb", "pomc",
              "pou1f1", "LOC101158123", "esr2", "nr4a2", "pax7", "LOC101165601", "gata2", "LOC101163490",
              "lhx3", "sox2.1", "gli3", "cftr", "LOC101170361", "ptprc"]]
QUICK_RNA = [(alias.get(g, g), d) for g, d in QUICK_RNA]
# ATAC: ホルモン遺伝子に最も強く結びつく peak–gene link のピーク
lk = pd.read_csv(os.path.join(CB, "peak_gene_links.tsv"), sep="\t")
QUICK_ATAC = []
for g in ["LOC101172582", "LOC101171460", "LOC100049402", "LOC101171658", "cga", "lhb", "fshb", "pomc"]:
    sub = lk[(lk.gene == g) & (lk.score > 0)].sort_values("score", ascending=False)
    if len(sub):
        QUICK_ATAC.append((sub.peak.iloc[0].replace("-", ":", 1), f"top linked peak of {disp(g)} (r = {sub.score.iloc[0]:.2f})"))
mot = [l.split("\t")[0] for l in gzip.open(os.path.join(CB, "motif", "exprMatrix.tsv.gz"), "rt")][1:]
QUICK_MOTIF = [(m, "JASPAR2024 motif, chromVAR deviation z-score") for m in
               ["POU1F1", "RFX2", "NR5A1", "Nr5A2", "ESR1", "ESRRB", "TBX19", "NR4A1", "GATA2", "NEUROD1",
                "SOX2", "Sox3", "TEAD1", "NKX2-4", "SPIB", "STAT1::STAT2", "IRF9"] if m in mot]

def write_common(d, label, name, prio, unit, quick, geneLabel=None, atac=False, matrix="matrix.mtx.gz"):
    with open(os.path.join(d, "metaDesc.tsv"), "w") as o:
        for k, v in COMMON_META_DESC:
            o.write(f"{k}\t{v}\n")
    with open(os.path.join(d, "colors.tsv"), "w") as o:
        for r in CT.itertuples():
            o.write(f"{r.celltype}\t{r.color}\n")
    conf = [
        f'name = "{name}"', f'shortLabel = "{label}"', f'priority = {prio}',
        f'exprMatrix = "{matrix}"', 'geneIdType = "raw"', 'meta = "meta.tsv"', 'metaDesc = "metaDesc.tsv"',
        'enumFields = ["WNN_cluster_res1"]', f'coords = {COORDS!r}',
        'clusterField = "cell_type"', 'labelField = "cell_type"',
        'enumOrder = {"cell_type": "celltype_order.txt", "group": "group_order.txt"}',
        'colors = {"cell_type": "colors.tsv"}',
        'markers = [{"file": "markers.tsv", "shortLabel": "Markers (as in Zenodo)"}]',
        f'unit = "{unit}"', 'showLabels = True', 'organisms = ["Medaka (O. latipes)"]', 'body_parts = ["pituitary"]',
        'radius = 3', 'quickGenesFile = "quickGenes.tsv"',
    ]
    with open(os.path.join(d, "quickGenes.tsv"), "w") as o:
        for g, desc in quick:
            o.write(f"{g}\t{desc}\n")
    if geneLabel:
        conf.append(f'geneLabel = "{geneLabel}"')
    if atac:
        conf.append('atacSearch = "ASM223467v1.ncbiMod"')
    open(os.path.join(d, "cellbrowser.conf"), "w").write("\n".join(conf) + "\n")
    with open(os.path.join(d, "desc.conf"), "w") as o:
        o.write(f'title = "{TITLE} - {label}"\n')
        o.write(f'abstract = """{ABSTRACT}"""\n')
        o.write(f'methods = """{METHODS}"""\n')
        o.write(f'custom = {{"Data access": "{DATA_ACCESS}"}}\n')

write_common(os.path.join(CB, "rna"), "Gene expression", "medaka-pituitary-rna", 1,
             "log(UMI per 10k + 1), SoupX-corrected", QUICK_RNA)
write_common(os.path.join(CB, "atac"), "Chromatin accessibility (peaks)", "medaka-pituitary-atac", 2,
             "fragment count", QUICK_ATAC, geneLabel="Peak", atac=True)
write_common(os.path.join(CB, "motif"), "TF motif activity (chromVAR)", "medaka-pituitary-motif", 3,
             "chromVAR deviation z-score", QUICK_MOTIF, geneLabel="Motif", matrix="exprMatrix.tsv.gz")

# ATAC の近傍遺伝子検索用の遺伝子座標（名前は最終オブジェクトと同じ, 論文の呼び名を併記）
import json
locs = {}
for r in GI.itertuples():
    locs.setdefault(r.chrom, []).append((int(r.start0), int(r.end), r.strand, f"{r.ncbi_gene_id}|{disp(r.feature_name)}"))
for c in locs:
    locs[c].sort()
cbdir = os.path.expanduser("~/cellbrowserData/genes"); os.makedirs(cbdir, exist_ok=True)
json.dump(locs, open(os.path.join(cbdir, "ASM223467v1.ncbiMod.json"), "w"))

for d in ["rna", "atac", "motif"]:
    print("== cbBuild", d, flush=True)
    subprocess.run(["cbBuild", "-o", SITE], cwd=os.path.join(CB, d), check=True)
print("done")
