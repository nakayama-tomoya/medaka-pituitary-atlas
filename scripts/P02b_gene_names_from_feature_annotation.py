"""P02b: 遺伝子名を最終オブジェクトの名前（feature_annotation.csv）にそろえる。
同名遺伝子の .1, .2 の付け方は Cell Ranger の feature 順で決まっており、GTF の出現順とは一致しない
（tRNA・miRNA で 131 遺伝子が食い違う）。そこで GTF の遺伝子と feature_annotation.csv を座標（chr, start, end, strand）で対応づける。
論文の表（22_table_annotation_markers.csv）で使う遺伝子の呼び名（例: LOC101171460 = gh）も別名として持たせる。
usage: python3 P02b_... <feature_annotation.csv> <22_table_annotation_markers.csv> <ref dir>
  入力: ref/gene_info.tsv, ref/transcripts_chr.bed（P02 の出力, GTF 由来）
  出力: ref/gene_info.tsv（上書き）, ref/transcripts_named.bed
"""
import sys, os
import pandas as pd

fa_f, tab_f, REF = sys.argv[1:4]
fa = pd.read_csv(fa_f, dtype={"ncbi_gene_id": str})
fa = fa[fa.start.notna()].copy()                     # 座標のない feature（あれば）は除く
fa["start"] = fa.start.astype(int); fa["end"] = fa.end.astype(int)
fa["ncbi_gene_id"] = fa.ncbi_gene_id.str.replace(r"\.0$", "", regex=True)
gi = pd.read_csv(os.path.join(REF, "gene_info.tsv"), sep="\t", dtype={"ncbi_gene_id": str})
gi = gi.rename(columns={"ncbi_gene_id": "gtf_gene_id"})

fa["key"] = fa.chr + ":" + (fa.start - 1).astype(str) + "-" + fa.end.astype(str) + fa.strand
gi["key"] = gi.chrom + ":" + gi.start0.astype(str) + "-" + gi.end.astype(str) + gi.strand
dup_fa = fa.key.duplicated(keep=False)
print("feature_annotation rows:", len(fa), " shared coordinates:", dup_fa.sum())

# 座標が一意なものは座標で、重複するものは名前（GTF の gene_name と接尾辞なしの名前）で対応づける
k2feat = fa[~dup_fa].set_index("key").feature_name.to_dict()
gi["feature_name_new"] = gi.key.map(k2feat)
amb = gi.feature_name_new.isna() & gi.key.isin(fa.key[dup_fa])
for i in gi.index[amb]:
    cand = fa[(fa.key == gi.at[i, "key"]) & (fa.feature_name.str.replace(r"\.\d+$", "", regex=True) == gi.at[i, "gene_name"])]
    if len(cand) == 1:
        gi.at[i, "feature_name_new"] = cand.feature_name.iloc[0]
print("GTF genes matched:", gi.feature_name_new.notna().sum(), "/", len(gi))

# 論文での呼び名（LOC 番号の遺伝子のみ別名を付ける）
tab = pd.read_csv(tab_f, encoding="utf-8-sig")
alias = {r.Name_in_dataset: r.Gene for r in tab.itertuples() if r.Gene != r.Name_in_dataset}
# 表 22 にない呼び名（例: tshbb = LOC105354380）は config/gene_aliases.tsv で追加する
extra = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "config", "gene_aliases.tsv")
if os.path.exists(extra):
    for r in pd.read_csv(extra, sep="\t").itertuples():
        alias[r.feature_name] = r.paper_name
print("aliases from the paper table:", alias)

fa_by_name = fa.set_index("feature_name")
out = gi[gi.feature_name_new.notna()].copy()
out["feature_name"] = out.feature_name_new
out["ncbi_gene_id"] = out.feature_name.map(fa_by_name.ncbi_gene_id)
desc = out.feature_name.map(fa_by_name.description)
out["product"] = desc.where(desc.notna() & (desc != ""), out["product"])
out["paper_name"] = out.feature_name.map(alias).fillna("")
cols = ["gene_name", "feature_name", "paper_name", "ncbi_gene_id", "chrom", "start0", "end", "strand", "biotype", "product"]
out[cols].sort_values(["chrom", "start0"]).to_csv(os.path.join(REF, "gene_info.tsv"), sep="\t", index=False)

# 転写産物 BED の表示名: 親遺伝子の座標 → feature_name（GTF の gene_name と座標で親を探す）
tx = pd.read_csv(os.path.join(REF, "transcripts_chr.bed"), sep="\t", header=None)
g = out[["gene_name", "chrom", "start0", "end", "feature_name", "paper_name"]]
names = []
by = {k: v for k, v in g.groupby(["gene_name", "chrom"])}
for r in tx.itertuples(index=False):
    sub = by.get((r[3], r[0]))
    nm = r[3]
    if sub is not None:
        ov = sub[(sub.start0 <= r[1]) & (sub.end >= r[2])]
        if len(ov) == 0:
            ov = sub[(sub.start0 < r[2]) & (sub.end > r[1])]
        if len(ov):
            nm = ov.feature_name.iloc[0]
            if ov.paper_name.iloc[0]:
                nm = f"{nm} ({ov.paper_name.iloc[0]})"
    names.append(nm)
tx[3] = names
tx.iloc[:, :12].sort_values([0, 1]).to_csv(os.path.join(REF, "transcripts_named.bed"), sep="\t", header=False, index=False)
print("object features without a GTF gene (not shown in the gene track):",
      len(set(fa.feature_name) - set(out.feature_name)))
