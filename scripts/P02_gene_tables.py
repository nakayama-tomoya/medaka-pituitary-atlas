"""P02: 改変GTFから遺伝子表（座標・鎖・産物名）を作る。
出力:
  ref/genes_chr.bed.gz      遺伝子単位 BED6+ (chr名, 0-based) : igv.js 用ではなく表・Cell Browser 用
  ref/gene_info.tsv         gene_name, gene_id(NCBI GeneID), chr, start, end, strand, biotype, product
  ref/transcripts_chr.bed   転写産物単位 BED12 (chr名) : igv.js の遺伝子トラック用（後で bgzip/tabix）
  ~/cellbrowserData/genes/ASM223467v1.ncbiMod.json  Cell Browser の ATAC 近傍遺伝子検索用
usage: python3 P02_gene_tables.py <gtf> <chrom_map.tsv> <outdir>
"""
import sys, re, json, gzip, os
from collections import defaultdict

gtf, cmap_f, outdir = sys.argv[1:4]
cmap = {}
for l in open(cmap_f):
    if l.startswith("chr_name"):
        continue
    c, ref = l.split("\t")[:2]
    cmap[ref] = c

attr_re = re.compile(r'(\S+) "([^"]*)"')
genes = {}                       # gene_id -> dict
tx = defaultdict(lambda: {"exons": [], "cds": []})
tx_gene = {}
products = defaultdict(list)

def clean_product(p):
    p = re.sub(r",? transcript variant \S+", "", p)
    p = re.sub(r" isoform \S+$", "", p)
    return p

for line in open(gtf):
    if line.startswith("#"):
        continue
    f = line.rstrip("\n").split("\t")
    if len(f) < 9 or f[0] not in cmap or cmap[f[0]] == "chrMT":
        continue
    a = dict(attr_re.findall(f[8]))
    chrom = cmap[f[0]]
    s, e = int(f[3]) - 1, int(f[4])
    if f[2] == "gene":
        genes[a["gene_id"]] = dict(name=a.get("gene_name", a["gene_id"]), chrom=chrom, start=s, end=e,
                                   strand=f[6], biotype=a.get("gene_biotype", ""))
    elif f[2] in ("exon", "CDS"):
        t = a.get("tx_id") or a.get("transcript_id")
        if not t:
            continue
        tx_gene[t] = a["gene_id"]
        tx[t]["chrom"], tx[t]["strand"] = chrom, f[6]
        tx[t]["exons" if f[2] == "exon" else "cds"].append((s, e))
        if "product" in a:
            products[a["gene_id"]].append(clean_product(a["product"]))

os.makedirs(outdir, exist_ok=True)
with open(os.path.join(outdir, "gene_info.tsv"), "w") as o:
    o.write("gene_name\tncbi_gene_id\tchrom\tstart0\tend\tstrand\tbiotype\tproduct\n")
    for gid, g in sorted(genes.items(), key=lambda x: (x[1]["chrom"], x[1]["start"])):
        prod = products[gid][0] if products[gid] else ""
        o.write(f"{g['name']}\t{gid}\t{g['chrom']}\t{g['start']}\t{g['end']}\t{g['strand']}\t{g['biotype']}\t{prod}\n")

with open(os.path.join(outdir, "transcripts_chr.bed"), "w") as o:
    rows = []
    for t, d in tx.items():
        ex = sorted(set(d["exons"]))
        if not ex:
            continue
        gid = tx_gene[t]; g = genes.get(gid)
        name = g["name"] if g else gid
        s, e = ex[0][0], max(x[1] for x in ex)
        if d["cds"]:
            ts, te = min(x[0] for x in d["cds"]), max(x[1] for x in d["cds"])
        else:
            ts = te = s
        sizes = ",".join(str(b - a) for a, b in ex)
        starts = ",".join(str(a - s) for a, b in ex)
        rows.append((d["chrom"], s, e, f"{name}", 0, d["strand"], ts, te, "0", len(ex), sizes, starts, t))
    for r in sorted(rows, key=lambda x: (x[0], x[1])):
        # igv.js は BED の 4列目を表示名に使う。転写産物IDは13列目に残す
        o.write("\t".join(map(str, r)) + "\n")

# Cell Browser 用: chrom -> [(start, end, strand, "id|symbol")]
locs = defaultdict(list)
for gid, g in genes.items():
    locs[g["chrom"]].append((g["start"], g["end"], g["strand"], f"{gid}|{g['name']}"))
for c in locs:
    locs[c].sort()
cbdir = os.path.expanduser("~/cellbrowserData/genes")
os.makedirs(cbdir, exist_ok=True)
json.dump(locs, open(os.path.join(cbdir, "ASM223467v1.ncbiMod.json"), "w"))
print(len(genes), "genes;", len(tx), "transcripts")
