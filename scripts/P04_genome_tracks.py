"""P04: igv.js 用のゲノムトラックを作る（遺伝子, ピーク, peak–gene link, 遺伝子検索索引, 細胞型トラックの一覧）。
細胞型別カバレッジ（bigWig）は P05 で作る。
usage: python3 P04_genome_tracks.py <portal_dir> <bin_dir(bedToBigBed のある場所)>
  入力: ref/gene_info.tsv・ref/transcripts_named.bed（P02 + P02b）, cb_input/（P01）, config/celltypes.tsv
"""
import sys, os, re, json, subprocess
import pandas as pd

P, BIN = sys.argv[1], sys.argv[2]
REF, CB = os.path.join(P, "ref"), os.path.join(P, "cb_input")
OUT = os.path.join(P, "site", "genome", "data")
TMP = os.path.join(P, "build")
os.makedirs(OUT, exist_ok=True); os.makedirs(TMP, exist_ok=True)
SIZES = os.path.join(REF, "chrom.sizes.chr")
bb = lambda typ, src, dst: subprocess.run([os.path.join(BIN, "bedToBigBed"), "-tab", f"-type={typ}", src, SIZES, dst], check=True)

gi = pd.read_csv(os.path.join(REF, "gene_info.tsv"), sep="\t", dtype={"ncbi_gene_id": str}, keep_default_na=False)

# 1) 遺伝子モデル（転写産物単位）。表示名は最終オブジェクトの名前（論文での呼び名を括弧で併記）
bb("bed12", os.path.join(REF, "transcripts_named.bed"), os.path.join(OUT, "genes_ncbi_mod.bb"))

# 2) MACS3 ピーク
pk = pd.read_csv(os.path.join(CB, "macs3_peaks.bed"), sep="\t", header=None).sort_values([0, 1])
assert (pk[2] > pk[1]).all() and len(pk) == 75140
pk.to_csv(os.path.join(TMP, "peaks.bed"), sep="\t", header=False, index=False)
bb("bed4", os.path.join(TMP, "peaks.bed"), os.path.join(OUT, "macs3_peaks.bb"))

# 3) peak–gene link（BEDPE: ピーク ↔ 遺伝子の TSS）。TSS は gene_info（= feature_annotation の座標）から
lk = pd.read_csv(os.path.join(CB, "peak_gene_links.tsv"), sep="\t")
g = gi.set_index("feature_name")
tss = {f: (r.chrom, int(r.start0) if r.strand == "+" else int(r.end) - 1) for f, r in g.iterrows()}
rows, bad = [], 0
for r in lk.itertuples():
    c, ps, pe = r.peak.split("-")
    t = tss[r.gene]
    # Links の start/end はピーク中心と TSS を結ぶ区間。TSS がどちらかの端にあることを確認する
    if t[1] + 1 not in (r.start, r.end) and t[1] not in (r.start, r.end):
        bad += 1
    rows.append((c, int(ps) - 1, int(pe), t[0], t[1], t[1] + 1, r.gene, round(r.score, 3), f"{r.pvalue:.2e}"))
print("links:", len(rows), " TSS not at a link end:", bad)
bp = pd.DataFrame(rows).sort_values([0, 1])
bp[bp[7] > 0].to_csv(os.path.join(OUT, "peak_gene_links_pos.bedpe"), sep="\t", header=False, index=False)
bp[bp[7] < 0].to_csv(os.path.join(OUT, "peak_gene_links_neg.bedpe"), sep="\t", header=False, index=False)

# 4) 遺伝子検索の索引: [feature_name, paper_name, product, chrom, start0, end, strand]
gj = [[r.feature_name, r.paper_name, r.product, r.chrom, int(r.start0), int(r.end), r.strand] for r in gi.itertuples()]
json.dump(gj, open(os.path.join(OUT, "gene_index.json"), "w"), separators=(",", ":"))

# 5) 細胞型トラックの一覧（順番・グループ・色は論文の図と同じ）
ct = pd.read_csv(os.path.join(P, "config", "celltypes.tsv"), sep="\t")
n = pd.read_csv(os.path.join(CB, "cell_celltype.tsv"), sep="\t").cell_type.value_counts()
slug = lambda s: re.sub(r"[^A-Za-z0-9]+", "_", s).strip("_")
default_on = {"Lactotrope_1", "Somatotrope_1", "Somatolactotrope_1", "Thyrotrope", "Gonadotrope_LH", "Gonadotrope_FSH",
              "Corticotrope", "Melanotrope", "phod1+ cell", "lhx3+ NH_gli3", "Pituicyte-like"}
tracks = [dict(cell_type=r.celltype, group=r.group, n_cells=int(n[r.celltype]), color=r.color,
               file=f"bw/{slug(r.celltype)}.bw", default=r.celltype in default_on) for r in ct.itertuples()]
json.dump(dict(tracks=tracks), open(os.path.join(OUT, "celltype_tracks.json"), "w"), indent=1, ensure_ascii=False)

# 6) 配布用の表
gi.to_csv(os.path.join(OUT, "gene_info.tsv"), sep="\t", index=False)
for f in ["chrom_map.tsv", "chrom.sizes.chr"]:
    subprocess.run(["cp", os.path.join(REF, f), OUT], check=True)
print("tracks:", [t["file"] for t in tracks][:6], "...")
