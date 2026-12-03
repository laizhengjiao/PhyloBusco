# PhyloBUSCO

A pipeline script (`phylobusco.sh`) for phylogenomic analysis based on BUSCO single-copy genes. It covers the full workflow: BUSCO extraction, alignment, concatenation-based tree inference, coalescent species tree inference, and result visualization.

## Dependencies

| Software | Purpose | Required by |
| --- | --- | --- |
| Bash ≥ 4, awk, sort, find, xargs | Base runtime | All |
| [BUSCO](https://busco.ezlab.org/) (lineage datasets must be downloaded in advance) | Single-copy gene identification (`--offline` mode) | `extract` |
| Perl | Cleaning faa files | `extract` |
| [MAFFT](https://mafft.cbrc.jp/alignment/software/) | Multiple sequence alignment | `phylogeny` |
| [trimAl](https://github.com/inab/trimal) (optional) | Alignment trimming (`-automated1`) | `phylogeny -trimal` |
| [IQ-TREE 3](https://iqtree.github.io/) (`iqtree3`) | Concatenated matrix tree inference | `phylogeny` |
| [FastTree](http://www.microbesonline.org/fasttree/) or IQ-TREE (`iqtree3`/`iqtree2`/`iqtree`) | Gene tree inference | `speciestree` |
| [wASTRAL](https://github.com/chaoszhang/ASTER) (`wastral`) | Species tree inference | `speciestree` |
| Python 3 | Built-in Python modules | `sra2species`, `matrixheatmap`, `itolcolourconfig` |
| requests, beautifulsoup4 (auto-installed via pip if missing) | Querying NCBI SRA (internet required) | `sra2species` |
| numpy, matplotlib (auto-installed via pip if missing) | Plotting | `matrixheatmap` |

All external programs must be available in your `PATH`.

## Installation

```bash
chmod +x phylobusco.sh
./phylobusco.sh -h
```

## Subcommands

| Command | Description |
| --- | --- |
| `extract` | Run BUSCO and extract cleaned single-copy gene faa files |
| `phylogeny` | Parallel MAFFT alignment → (optional) trimAl → concatenation → IQ-TREE 3 |
| `speciestree` | Build gene trees (FastTree / IQ-TREE) and infer a species tree with wASTRAL |
| `matrixheatmap` | Plot amino-acid polymorphism curves and a gene-missing heatmap from the concatenated matrix (PDF) |
| `itolcolourconfig` | Generate an iTOL `DATASET_COLORSTRIP` config file from a CSV/TSV table |
| `sra2species` | Look up species names for NCBI SRA accessions and rename SRA-named files/folders by species |

Use `-h` with any subcommand to see all options, e.g. `./phylobusco.sh phylogeny -h`.

## Typical Workflow

### 1. extract: Extract single-copy genes with BUSCO

```bash
./phylobusco.sh extract \
    -gf genomes/ -tf transcriptomes/ -pf proteins/ \
    -l busco_downloads/lineages/insecta_odb10 \
    -o busco_out -t 16
```

At least one of `-gf` / `-tf` / `-pf` is required. Common options: `-c N` processes only the first N files, `-k` keeps raw BUSCO results (`<output>/.busco_raw`), `-co` only re-cleans existing raw results, and `-f` overwrites the output directory. Sequences containing internal stop codons are removed.

Output: `busco_out/<genome|transcriptome|protein>/<species>/*.faa`, `clean_report.tsv`, `excluded_internal_stop.txt`.

### 2. phylogeny: Alignment, concatenation and tree inference

```bash
./phylobusco.sh phylogeny -if busco_out -o phylo_out \
    -p 0.9 -t 32 -j 8 -trimal -og Species_A,Species_B
```

| Option | Description | Default |
| --- | --- | --- |
| `-p` | Gene species-coverage threshold (0–1) | 1 |
| `-mafalg` | MAFFT algorithm: auto, linsi, einsi, ginsi, fftns, fftnsi, nwns, nwnsi, qinsi, xinsi, retree1, retree2 | auto |
| `-t` / `-j` | Total threads / number of genes aligned in parallel | 4 / same as `-t` |
| `-trimal` | Trim alignments with trimAl | off |
| `-ub` | Ultrafast bootstrap replicates (≥ 1000) | 5000 |
| `-m` | Substitution model | MFP+MERGE |
| `-iqm` | Model selection criterion: AIC, AICc, BIC, mAIC | BIC |
| `-rc` | `--rcluster` percentage (1–100) | — |
| `-og` | Outgroup(s), comma-separated | — |
| `-kog` | Exclude outgroups from species-coverage filtering | off |

Main output: `mafft/`, `trimal/`, `concatenation/concatenation.fa`, `concatenation/analysis.partitions`, `iqtree3/concatenation.*`, `phylogeny.log`.

### 3. speciestree: Coalescent species tree

```bash
./phylobusco.sh speciestree -alinfiles phylo_out/trimal -o st_out -bt fasttree -t 16
```

`-bt` accepts `fasttree` (default) or `iqtree`; `-j` sets the number of gene trees built in parallel; `-ub` sets IQ-TREE bootstrap replicates (default 1000). The species tree is inferred with `wastral -S -R -u 3`.

Output: `st_out/genetrees/all_gene_trees.tre`, `st_out/final_species_tree/species_tree.tre`.

### 4. matrixheatmap: Matrix quality visualization

```bash
./phylobusco.sh matrixheatmap \
    --fasta phylo_out/concatenation/concatenation.fa \
    --partition phylo_out/concatenation/analysis.partitions \
    -o heatmap_out
```

Optional: `--prefix` (default matrixheatmap), `--window` (sliding window size, default 50 aa), `--fig-width` (default 16), `--row-height` (default 0.16), `--box-mode length|equal` (default length).

### 5. itolcolourconfig: iTOL color strip

```bash
./phylobusco.sh itolcolourconfig --csv groups.csv -o itol_colorstrip.txt
```

The first column of the input table must be `Scientificname`, and the table must contain exactly one grouping column. Optional: `--delimiter auto|,|tab|;`, `--dataset-label`, `--legend-title`, `--strip-width` (default 25), `--color-branches 0|1` (default 1).

### Other: sra2species

```bash
./phylobusco.sh sra2species -S SRR1234567 SRR7654321   # Print SRA accessions and species names
./phylobusco.sh sra2species -F sra_list.txt            # Read accessions from a file
./phylobusco.sh sra2species -D raw_data/               # Rename SRA-named files/folders in a directory to species names
```

`-S`, `-F` and `-D` are mutually exclusive.
