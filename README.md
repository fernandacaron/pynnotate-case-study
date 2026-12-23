# pynnotate case study: amphibian mitogenomes

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25574345.svg)](https://doi.org/10.5281/zenodo.25574345)

Scripts, reference data and commands used in the amphibian case study of:

> Caron, F. S.\*, Magalhães, F. M.\*, Salles, M. M. A., Nunes, B., & Domingos, F. M. C. B. (2027). pynnotate: a flexible tool for retrieving and processing GenBank data in molecular evolution research and education. *Manuscript in review.*

The workflow starts from the outputs of [pynnotate](https://github.com/fernandacaron/pynnotate) v1.1.0 ([10.5281/zenodo.25507255](https://doi.org/10.5281/zenodo.25507255)) and produces a concatenated supermatrix and partition files ready for phylogenetic inference. A full description of every step is given in Appendix S1 of the article.

## Contents

```
scripts/
  01_gene_processing.py              multi-reference BLAST gene recovery and
                                     reference-guided orientation standardisation
  02_prepare_nd6_for_alignment.py    reverse-complements ND6 before alignment
  03_build_phylogenetic_dataset.py   alignment, quality control, concatenation
                                     and partition files
reference_library/
  amphibia_32refs/                   32 annotated amphibian mitogenomes (BLAST library)
  amphibia_single_ref/               single reference used for orientation (KF049927)
accessions/
  unannotated_accessions.txt         204 records without annotated genes (from the pynnotate log)
  outgroup_accessions.txt            5 outgroup mitogenomes
```

## Requirements

| Software | Version used |
|---|---|
| Python | 3.10.8 |
| Biopython | 1.88 |
| tqdm | any recent version |
| BLAST+ (`blastn`, `makeblastdb`) | 2.6.0 |
| MAFFT | 7.526 |
| Gblocks | 1.0 (Bioconda) |
| IQ-TREE | 3.1.4 |

All programs must be available on the `PATH`. With conda:

```bash
conda install -c conda-forge -c bioconda blast mafft gblocks iqtree biopython tqdm
```

## 1. Retrieve the data with pynnotate

Run pynnotate v1.1.0 three times (graphical interface or command line), always with genome type *Animal mitochondria*, *Strict* filtering mode, header field `organism` and **Include GenBank ID in header unchecked**:

| Run | Input | Other settings | Output folder |
|---|---|---|---|
| Annotated mitogenomes | Organism `Amphibia`, refine search *Mitogenome*, minimum length 4000 bp | Separate gene extraction on | `data/Amphibia_annotated/` |
| Unannotated records | GenBank IDs from `accessions/unannotated_accessions.txt` | Separate gene extraction off | `data/Amphibia_unannotated/` |
| Outgroups | GenBank IDs from `accessions/outgroup_accessions.txt` | Separate gene extraction on | `data/Amphibia_outgroup/` |

The list of unannotated records can be regenerated from the log of the first run:

```bash
grep "Gene extraction failed: no annotated gene features were found in the GenBank record:" log.txt \
  | sed 's/.*record: //' | tr -d ' ' > unannotated_accessions.txt
```

GenBank changes over time, so a new search may return a slightly different set of records. The exact pynnotate outputs used in the article are archived with this repository (see *Data*).

## 2. Run the workflow

From the repository root:

```bash
# 2.1 Multi-reference recovery of genes from the unannotated mitogenomes
python3 scripts/01_gene_processing.py --map_unverified --map_method multiblast \
  --input data/Amphibia_unannotated/sequences.fasta \
  --reference_genome reference_library/amphibia_32refs \
  --output data/Amphibia_unannotated/genes_multiref \
  --log data/Amphibia_unannotated/logs_multiblast \
  --threads 6 --min_identity 0.70 --strong_identity 0.85 --min_length 200

mkdir -p data/Amphibia_unannotated/genes
for f in data/Amphibia_unannotated/genes_multiref/*_70.fasta; do
  gene=$(basename "$f" _70.fasta)
  cp "$f" "data/Amphibia_unannotated/genes/${gene}.fasta"
done

# 2.2 Reference-guided orientation standardisation
REF=reference_library/amphibia_single_ref/amphibia_single_reference.gb
for D in Amphibia_annotated Amphibia_unannotated Amphibia_outgroup; do
  python3 scripts/01_gene_processing.py --input data/$D/genes \
    --reference_genome $REF --output data/$D/genes_standardized \
    --log data/$D/logs_orientation --threads 6
done

# 2.3 Final gene sets and ND6 preparation
for D in Amphibia_annotated Amphibia_unannotated Amphibia_outgroup; do
  mkdir -p data/final_gene_sets/$D
  cp data/$D/genes_standardized/*.fasta data/final_gene_sets/$D/
done
for DIR in data/final_gene_sets/*; do
  python3 scripts/02_prepare_nd6_for_alignment.py --input_dir "$DIR" --gene ND6
done

# 2.4 Alignment, quality control, supermatrix and partitions
python3 scripts/03_build_phylogenetic_dataset.py --inputs data/final_gene_sets \
  --output results/amphibia_alignment_op2_ep015 --threads 8 \
  --translation_table 2 --trim_flanks 0.25 --min_seq_occupancy 0.30 \
  --save_prefiltered --detect_best_frame --gblocks_mode moderate \
  --sparse_triple_occupancy 0.50 \
  --mafft_args --retree 2 --op 2 --ep 0.15 --kimura 100 --maxiterate 1000

# 2.5 Maximum-likelihood inference
cd results/amphibia_alignment_op2_ep015
iqtree3 -s supermatrix.fasta -p partitions/partitions_grouped.txt -st DNA \
  -m GTR+I+G4 -B 1000 -T 4
```

The number of threads affects runtime, not results.

## Expected results

| | |
|---|---|
| Records returned by the pynnotate query | 2,762 |
| Species retained from annotated records (Strict mode) | 846 (994 records) |
| Unannotated records / retained after gene recovery | 204 / 201 |
| Terminals in the supermatrix | 1,052 (1,047 amphibians + 5 outgroups) |
| Loci | 33 (13 protein-coding, 2 rRNA, 18 tRNA genes) |
| Aligned positions | 14,578 |

## Notes

- `03_build_phylogenetic_dataset.py` accepts both Gblocks output names (`<file>-gb` from Gblocks 0.91b and `<file>-gb.fa` from the Bioconda Gblocks 1.0 build) and stops with an error if Gblocks produces no output, so that RNA alignments are never passed on unfiltered.
- Positional tRNA-Leu and tRNA-Ser files produced by pynnotate are not present in the reference annotation and are skipped during standardisation.
- Automated processing does not replace biological validation. Inspect the logs, alignments and tree before using the dataset in other analyses.

## Data

The pynnotate outputs, intermediate gene sets, alignments, supermatrix, partition files and IQ-TREE results used in the article are archived in Zenodo: [10.5281/zenodo.25577167](https://doi.org/10.5281/zenodo.25577167).

## Citation

If you use these scripts, please cite the article above and this repository, archived in Zenodo: [10.5281/zenodo.25574345](https://doi.org/10.5281/zenodo.25574345) (see also `CITATION.cff`).

## License

MIT (see `LICENSE`).
