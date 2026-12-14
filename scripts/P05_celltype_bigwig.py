"""P05: ATAC fragments から細胞型別の pseudo-bulk カバレッジ（bigWig）を作る。
信号 = Tn5 挿入点（各 fragment の両端）を BIN bp ごとに数え、細胞型ごとの総挿入数で CPM に正規化
（値 = その bin の挿入数 / 細胞型の総挿入数 × 1e6）。chr1–chr24 のみ。
usage: python P05_celltype_bigwig.py <fragments.tsv.gz> <cell_celltype.tsv> <celltype_tracks.json> <chrom.sizes> <outdir> [BIN=20]
"""
import sys, os, json, gzip
import numpy as np, pandas as pd, pyBigWig

frag, cellf, manf, sizesf, outdir = sys.argv[1:6]
BIN = int(sys.argv[6]) if len(sys.argv) > 6 else 20
os.makedirs(outdir, exist_ok=True)

man = json.load(open(manf))["tracks"]
cts = [t["cell_type"] for t in man]
ct_idx = {c: i for i, c in enumerate(cts)}
cells = pd.read_csv(cellf, sep="\t")
bc2ct = dict(zip(cells.barcode, cells.cell_type.map(ct_idx)))
sizes = [l.split()[:2] for l in open(sizesf)]
sizes = [(c, int(n)) for c, n in sizes if c != "chrMT"]
size_d = dict(sizes)

store = {c: {} for c in size_d}           # chrom -> {ct_index: (bin_idx, counts)}
total = np.zeros(len(cts), dtype=np.int64)

def flush(chrom, starts, ends, cti):
    nb = size_d[chrom] // BIN + 1
    pos = np.concatenate([starts, ends - 1]) // BIN
    k = np.concatenate([cti, cti]).astype(np.int64)
    flat = np.bincount(k * nb + pos, minlength=len(cts) * nb).reshape(len(cts), nb)
    for i in range(len(cts)):
        nz = np.flatnonzero(flat[i])
        if len(nz):
            store[chrom][i] = (nz, flat[i, nz].astype(np.float64))
            total[i] += flat[i, nz].sum()

cur, buf = None, []
reader = pd.read_csv(frag, sep="\t", header=None, comment="#", usecols=[0, 1, 2, 3],
                     names=["chrom", "start", "end", "bc"], dtype={"chrom": str, "start": np.int64, "end": np.int64, "bc": str},
                     chunksize=5_000_000)
n_used = 0
for ch in reader:
    ch = ch[ch.chrom.isin(size_d.keys())]
    ch = ch.assign(ct=ch.bc.map(bc2ct)).dropna(subset=["ct"])
    n_used += len(ch)
    for chrom, sub in ch.groupby("chrom", sort=False):
        if cur is not None and chrom != cur:
            d = pd.concat(buf); flush(cur, d.start.values, d.end.values, d.ct.values); buf = []
        cur = chrom
        buf.append(sub[["start", "end", "ct"]])
    print(f"... {n_used:,} fragments from annotated cells (at {cur})", flush=True)
if buf:
    d = pd.concat(buf); flush(cur, d.start.values, d.end.values, d.ct.values)

summary = []
for i, t in enumerate(man):
    path = os.path.join(outdir, os.path.basename(t["file"]))
    bw = pyBigWig.open(path, "w")
    bw.addHeader(sizes, maxZooms=10)
    scale = 1e6 / total[i] if total[i] else 0
    for c, _ in sizes:
        if i in store[c]:
            idx, v = store[c][i]
            bw.addEntries(c, (idx * BIN).astype(np.int64).tolist(), values=(v * scale).round(4).tolist(), span=BIN)
    bw.close()
    summary.append((t["cell_type"], t["n_cells"], int(total[i]), os.path.getsize(path)))
s = pd.DataFrame(summary, columns=["cell_type", "n_cells", "tn5_insertions", "bigwig_bytes"])
s.to_csv(os.path.join(outdir, "bigwig_summary.tsv"), sep="\t", index=False)
print(s.to_string()); print("total MB:", round(s.bigwig_bytes.sum() / 1e6, 1))
