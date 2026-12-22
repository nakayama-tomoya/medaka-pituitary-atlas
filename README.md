# Medaka pituitary multiome atlas – web portal

Static website for browsing the single-nucleus multiome (RNA + ATAC) dataset of the adult female medaka pituitary.
It is served with GitHub Pages and needs no server-side code.

| Page | Path | Built with |
|---|---|---|
| Overview and downloads | `site/index.html` | hand-written HTML |
| Cell browser (expression, peaks, motif activity) | `site/cells/` | [UCSC Cell Browser](https://cellbrowser.readthedocs.io) `cbBuild` |
| Genome browser (cell-type ATAC coverage, peaks, peak–gene links) | `site/genome/` | [igv.js](https://github.com/igvteam/igv.js) 3.1.1 (vendored, MIT) |

The reference FASTA for the genome browser (about 240 MB) is larger than GitHub's per-file limit, so it is not in the repository.
The workflow `.github/workflows/pages.yml` downloads it from NCBI, checks the md5, renames chromosomes to chr1–chr24, compresses it with bgzip, and adds it to the published site.

## Rebuilding from the analysis object

Inputs: `ol_pituitary_multiome_final.rds` (Seurat/Signac object), `atac_fragments_mod.tsv.gz` (chr-named fragments) and
`GCF_002234675.1_ASM223467v1_genomic_mod.gtf`.

```bash
export LANG=C.UTF-8 LC_ALL=C.UTF-8                                                     # needed for correct text in figures/tables
Rscript scripts/P01_export_cellbrowser.R ol_pituitary_multiome_final.rds cb_input config/celltypes.tsv
python3 scripts/P02_gene_tables.py GCF_002234675.1_ASM223467v1_genomic_mod.gtf ref/chrom_map.tsv ref
python3 scripts/P02b_gene_names_from_feature_annotation.py zenodo_upload/feature_annotation.csv \
        results/22_table_annotation_markers.csv ref                                  # names = object names (+ paper names)
python3 scripts/P03_build_cellbrowser.py . zenodo_upload                             # -> site/cells/ (markers = Zenodo tables)
python3 scripts/P04_genome_tracks.py . <dir with bedToBigBed>                        # -> site/genome/data/
python  scripts/P05_celltype_bigwig.py atac_fragments_mod.tsv.gz cb_input/cell_celltype.tsv \
        site/genome/data/celltype_tracks.json ref/chrom.sizes.chr site/genome/data/bw 20
bash    scripts/P06_reference_fasta.sh site/genome/ref                               # local preview only
python3 -m http.server -d site 8000                                                  # preview at http://localhost:8000
```

Software: R 4.4 with Seurat 5.5.1 / Signac 1.16.0; Python 3 with pandas, numpy, pyBigWig; cellbrowser (pip);
UCSC `bedToBigBed`; samtools / bgzip.

## Notes

- Gene annotation (details in the README of the Zenodo record): the Cell Ranger ARC reference used a GTF converted from the RefSeq GFF3
  (Annotation Release 103) with gffread, with transcripts lacking a `gene_id` removed and the records sorted (10x Genomics cellranger issue #133);
  no filtering by gene biotype, so rRNA and miRNA genes are included. The analysed object, the gene tables and the genome-browser gene track use
  `GCF_002234675.1_ASM223467v1_genomic_mod.gtf`: the RefSeq GTF with `gene_id` replaced by the NCBI GeneID and `gene_biotype` copied to every record.
- Chromosome names: chr1–chr24 = RefSeq NC_019859.2–NC_019882.2 (`site/downloads/chrom_map.tsv`).
- Cell populations, their order, groups and colours follow the paper figures (`config/celltypes.tsv`).
- Gene names are the names in the analysed object (`feature_annotation.csv` in Zenodo): duplicated NCBI symbols carry
  Cell Ranger's `.1`, `.2` suffixes (for example `sox2.1` is the gene annotated as "SOX3 protein").
  LOC genes named in the paper are shown with that name as well: prl = LOC101172582, gh = LOC101171460,
  sl = LOC100049402, tshba = LOC101171658, tshbb = LOC105354380, phod1 = LOC101165601, opn5l1c = LOC101163490 (and a few "-like" names).
- GitHub Pages is not an archive. Raw reads: DDBJ DRA015355 (BioProject PRJDB14968).
  Processed data and the analysed object: Zenodo doi:10.5281/zenodo.23939923.

## How to cite

If you use these data, please cite the article and the dataset:

- Nakayama, T. & Yoshimura, T. A single-nucleus multiome atlas of gene expression and chromatin accessibility in the medaka pituitary (in preparation).
- Nakayama, T. & Yoshimura, T. Zenodo https://doi.org/10.5281/zenodo.23939923 (2026).

The citation will be updated when the article is published.

## Licence

Code: MIT. Data: CC BY 4.0. igv.js is MIT-licensed (`site/genome/vendor/LICENSE_igv.txt`).

The lateral view of the medaka brain in `site/assets/overview_workflow.svg` was modified from the Medaka Histological Atlas (Yuji Ishikawa, Masami Yoshimoto, and Hironobu Ito, Medaka Brain Atlas, edited by the Editorial Board of Medaka Histological Atlas of NBRP Medaka, https://shigen.nig.ac.jp/medaka/medaka_atlas/), with permission, under CC BY 4.0. The illustration of medaka in the same file was provided by Hiroya Kato.
