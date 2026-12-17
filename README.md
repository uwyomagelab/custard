# CUSTARD

**C**ommunity **U**nderstanding via **S**equencing of **T**axonomic **A**mplicons using **R**poC **D**atabase

CUSTARD profiles bacterial communities from paired-end Illumina reads using the *rpoC* gene. Give it your FASTQ files and a metadata sheet, and it gives you taxonomy, species-level classifications, functional predictions, and interactive visualizations.

---

## Why rpoC instead of 16S?

- **Single-copy gene** - no copy number bias. 16S has 1-15 copies per genome, inflating some taxa by up to 100×.
- **Better species resolution** - the 478 bp rpoC amplicon carries 3-5× more discriminating mutations than even full-length 16S for clinically important species like *S. aureus* vs *S. epidermidis*, *N. meningitidis* vs *N. gonorrhoeae*, and the *B. cereus*/*anthracis* complex.
- **Works on standard Illumina** - 2×300 paired-end, same library prep cost as 16S V4.

---

## Quick start

### 1. Install

```bash
git clone https://github.com/uwyomagelab/custard.git
cd custard
conda env create -f environment.yaml
conda activate custard
pip install -e .
```

### 2. Download databases (first time only)

```bash
custard setup
```

### 3. Run

```bash
custard run --input data/fastq/ --metadata metadata.tsv --threads 8
```

That's it. Results appear in `results/`.

---

## What you get

| Output | What it tells you |
|--------|-------------------|
| `asv_table_annotated.tsv` | Which bacteria are in each sample and how abundant they are, with taxonomy from multiple methods |
| `taxonomy/krona.html` | Interactive sunburst chart — click to explore taxonomy hierarchy by sample |
| `taxonomy/taxonomy_barplot.png` | Side-by-side community composition per sample group |
| `report.html` | Quality summary — read counts, what was filtered out, and why |
| `diversity/` | Alpha diversity (richness), beta diversity (PCoA ordination), rarefaction curves |
| `pathway_abundance.tsv` | Per-sample abundance of named KEGG pathways (e.g. "Glycolysis / Gluconeogenesis"), not bare KO IDs |
| `ko/ko_pca.png` | Functional profile comparison between groups, now run on named pathways |
| `ko/ko_pca_loadings.tsv` | Which pathways actually drive the separation seen in the PCA plot |
| `ko/pathway_differential_abundance.tsv` | Ranked, FDR-corrected test of which pathways differ between groups |
| `intermediate/` | Files needed by later steps, not meant to be read directly: trimmed and filtered FASTQs and cutadapt logs, `seqtab.rds`, per-ASV DADA2 taxonomy, `asv_predicted_kos.tsv` (per-ASV KO predictions), raw discarded-read files. Safe to delete after a run if you need the disk space (a later partial re-run will recompute them) |

Open `results/taxonomy/krona.html` in your browser for the best overview of your data.

---

## Pipeline overview

```
FASTQ files
    |
    v
Primer trimming (Cutadapt)
    |
    v
ASV inference (DADA2)
    |
    +---> Quality check (read tracking per sample)
    +---> Discarded reads analysis (what was lost and why)
    |
    +---> Taxonomy: DADA2 (genus) + exact species matching
    +---> Taxonomy: vsearch alignment (species level, 97% identity) [optional: --vsearch]
    +---> Taxonomy: Kraken2 (optional k-mer classifier)
    |
    +---> Functional prediction: KEGG orthologs -> named pathways,
    |     PCA with loadings, differential abundance between groups
    |
    +---> Visualizations: Krona sunburst, barplots, PCoA, rarefaction
    |
    v
HTML report + annotated ASV table
```

---

## Usage

### Basic

```bash
# Minimal — auto-detects file suffixes; group-based plots are skipped without metadata
custard run --input my_fastqs/

# With metadata — enables diversity analysis and grouped plots (any file name)
custard run --input my_fastqs/ --metadata samples.tsv

# More threads
custard run --input my_fastqs/ --metadata samples.tsv --threads 16

# Also run the slow exhaustive vsearch species-level search (off by default)
custard run --input my_fastqs/ --vsearch

# Validate without running
custard run --input my_fastqs/ --dry-run

# Generate a metadata template listing every sample found
custard metadata --input my_fastqs/ --out samples.tsv
```

### Samples and metadata

**Samples always come from your FASTQ files**: every `*_R1*` file with a matching `*_R2*` is processed. You do not need to rename files, and metadata never adds or removes samples.

The metadata file is optional. It is a tab- or comma-separated table with a `SampleID` and a `Group` column (extra columns are kept). It can have any file name; pass it with `--metadata`. Without the flag, CUSTARD uses a `metadata.tsv` located next to the FASTQ files (or one level up) if there is one, and prints which file it used. Use `--metadata none` to ignore it.

```
SampleID    Group
001_S1      Treatment
002_S2      Treatment
003_S3      Control
PCRBlnk     Blank
```

What happens with imperfect metadata (CUSTARD prints a warning for each):

- Sample in the FASTQs but not in the metadata: still processed, labelled `Unassigned`.
- Metadata row with no FASTQ files: ignored.
- No ID matches any file: stops with an error showing example IDs from both sides.
- A `--metadata` path that does not exist is an error (it is never silently ignored).

Sample names may contain only letters, digits, `.`, `_`, and `-` (no spaces or other shell metacharacters), since they are used as file names and pipeline arguments. CUSTARD validates this up front and stops with a clear message if a name is invalid. Blank/negative controls are not required, and are processed like any other sample; CUSTARD does not subtract contaminants found in blanks, so review them manually.

A resolved copy of your metadata (one row per FASTQ sample) is written to `results/metadata_resolved.tsv`.

### Species-level calls and `--vsearch`

By default CUSTARD assigns taxonomy with DADA2 (genus, plus exact-match species through `addSpecies`). The additional vsearch species search is an exhaustive search of every ASV against the whole reference database, which is by far the slowest step (tens of minutes to hours on a typical run). It is **off by default**; add `--vsearch` to run it. It adds the `vsearch_*` columns (species, identity, top hit, number of ties) to `asv_table_annotated.tsv`. In `config.yaml` this is `vsearch_species: true`.

### Using Snakemake directly (advanced)

All `custard run` does is generate a `config.yaml` and call Snakemake. Power users can edit `config.yaml` directly and invoke:

```bash
snakemake --cores 20
```

---

## Configuration

`config.yaml` is auto-generated by `custard run`, but you can edit it for fine-tuning:

```yaml
# Taxonomy method
method: "dada2"     # "dada2" (recommended) or "kraken2"

# DADA2 parameters
dada2:
  maxEE_F: 2        # increase to 3 if too many reads are lost
  maxEE_R: 2
  pool: false        # set to "pseudo" for low-diversity samples

# Vsearch species-level taxonomy
vsearch_taxonomy:
  identity: 0.97     # lower to 0.95 for genus-level calls
  top_n: 5

# KO functional prediction
ko_inference:
  top_n_hits: 10
```

DADA2 truncation lengths are auto-calculated from your read quality. After the first run, check `results/qc_plots.pdf` and adjust `truncLen_F`/`truncLen_R` in config if needed.

---

## Database

CUSTARD uses **rpocDB v3.1** (GTDB r232):
- 178,199 deduplicated rpoC amplicon sequences — one per unique sequence
- 23,449 genera, 53,563 named species
- Two-step classification: genus-level Bayesian (100% → 77% genus) + exact species matching
- Built from in-silico PCR of 578,676 GTDB representative genomes

The database is downloaded automatically by `custard setup`. It uses ~500 MB on disk.

---

## Primers

| Primer | Sequence | Length |
|--------|----------|--------|
| Forward | `MAYGARAARMGNATGYTNCARGA` | 23 bp |
| Reverse | `GMCATYTGRTCNCCRTCRAA` | 20 bp |

Amplicon: 521 bp with primers, 478 bp insert. Degenerate bases are handled natively.

---

## FAQ

**How long does a typical run take?**
3–10 minutes for 3–10 samples on a laptop. Most time is spent on DADA2 error learning and taxonomy assignment. Large studies (100+ samples) take 30–60 minutes.

**Can I use this on a cluster?**
Yes. Use Snakemake's cluster execution:
```bash
snakemake --cores 20 --executor slurm --default-resources mem_mb=64000
```

**Most ASVs are unclassified at species level.**
This is normal for environmental samples. The species call requires 100% identity to a named genome. Many environmental bacteria don't have named species yet. If you run with `--vsearch`, the `vsearch_*` columns in the annotated table show the best available match even at lower identity; without that flag those columns are not produced.

**Why is vsearch off by default, and why does it make my run slower?**
The vsearch species-level step is an exhaustive search: every ASV is compared against every sequence in the reference database, with no early stopping, so that the species call never depends on database order. This is by far the slowest step (tens of minutes to hours on a typical run) and it uses all available threads. Because of this it is **opt-in**: it only runs when you add `--vsearch` (`vsearch_species: true` in `config.yaml`), and enabling it will noticeably increase the run time. The default DADA2 assignment, which includes exact-match species calls, is much faster and is enough for most analyses.

**How do I interpret the Krona chart?**
Open `results/taxonomy/krona.html` in a web browser. Click on any slice to zoom into that taxonomic group. Use the sample tabs at the top to switch between samples. The size of each slice represents relative abundance.

**Can I use this for 16S data?**
The pipeline is designed for rpoC, but it is marker-agnostic in principle. You would need to change the primers, databases, and amplicon length in the config. The KO prediction step is rpoC-specific and would not apply.

---

## Citation

If you use CUSTARD in your work, please cite:

> Gomathinayagam S. *et al.* Single copy rpoC amplicon sequencing for high resolution microbiome profiling. *[In preparation].*

Please also cite: [DADA2](https://doi.org/10.1038/nmeth.3869), [Kraken2](https://doi.org/10.1186/s13059-019-1891-0), [vsearch](https://doi.org/10.7717/peerj.2584), [Cutadapt](https://doi.org/10.14806/ej.17.1.200), and [Snakemake](https://doi.org/10.12688/f1000research.29032.2).

---

## License

MIT License. See [LICENSE](LICENSE) for details.

---

## Contact

Developed by **Gomathinayagam S.**
Postdoctoral Researcher, MAGE Lab, University of Wyoming

For bug reports and feature requests, please [open an issue](https://github.com/uwyomagelab/custard/issues).
