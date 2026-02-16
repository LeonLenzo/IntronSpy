# IntronSpy

IntronSpy identifies intron-based marker candidates for duplex fluorescent probe design. Given two annotated fungal (or other eukaryotic) genomes, it finds conserved orthologous gene pairs with short divergent intronic regions flanked by sequences suitable for use as PCR primers — ideal for species-discriminating molecular diagnostics.

## How it works

1. **Gene extraction** — extracts gene sequences (including introns) from each genome using the GFF annotation, pulling real product annotations from the mRNA feature track
2. **BLAST** — runs blastn of genome 1 genes against a genome 2 database, filtering for orthologues within a user-defined identity range
3. **Alignment scanning** — for each orthologue pair, performs a pairwise alignment and slides a window looking for regions with:
   - A conserved left primer site (Tm ≥ target, ≤ max mismatches between species)
   - A divergent gap-free core (putative intron)
   - A conserved right primer site (Tm ≥ target, ≤ max mismatches between species)
4. **Output** — writes a TSV of all candidates (sorted by core divergence), a paired FASTA for alignment visualisation, and a run report

Each step is skipped if its output already exists, so the pipeline can be resumed or re-scanned with different parameters without repeating the BLAST.

## Requirements

- Python 3.8+
- [BLAST+](https://blast.ncbi.nlm.nih.gov/doc/blast-help/downloadblastdata.html) (`blastn`, `makeblastdb` on PATH)

No Python dependencies beyond the standard library.

## Installation

```bash
git clone https://github.com/LeonLenzo/IntronSpy.git
cd IntronSpy
```

## Input

For each genome you need:
- A genomic FASTA file matching the pattern `*genomic.fna`
- A GFF3 annotation file (`genomic.gff` or `*.gff`)

Place each genome in its own subdirectory:

```
IntronSpy/
  params.txt
  find_markers.py
  genome1/
    genome1_genomic.fna
    genomic.gff
  genome2/
    genome2_genomic.fna
    genomic.gff
```

## Usage

1. Edit `params.txt` to point to your genome directories and set your desired parameters
2. Run the pipeline:

```bash
python3 find_markers.py
```

Output is written to two top-level directories:

```
blast_output/
  genome1_vs_genome2/       ← reused on subsequent runs with same genomes
    db/
    blast_hits.tsv

runs/
  YYYYMMDD_HHMMSS/          ← one directory per scan run
    marker_candidates.tsv
    marker_candidates.fasta
    run_report.txt
```

To rerun the marker scan with different parameters (e.g. relaxed Tm or mismatch tolerance) without redoing BLAST, simply edit `params.txt` and run again — the existing `blast_hits.tsv` will be reused automatically.

To force a fresh BLAST (e.g. after changing identity thresholds), delete `blast_output/genome1_vs_genome2/`.

## Parameters (`params.txt`)

| Parameter | Default | Description |
|---|---|---|
| `GENOME_DIR_1` | — | Directory containing genome 1 `.fna` and `.gff` |
| `GENOME_DIR_2` | — | Directory containing genome 2 `.fna` and `.gff` |
| `BLAST_DIR` | `blast_output` | Root directory for BLAST outputs |
| `RUNS_DIR` | `runs` | Root directory for timestamped scan outputs |
| `WORKERS` | `16` | Parallel worker processes for alignment scanning |
| `BLAST_THREADS` | `4` | Threads for blastn |
| `BLAST_MIN_IDENTITY` | `80` | Minimum % identity for orthologue hits |
| `BLAST_MAX_IDENTITY` | `97` | Maximum % identity for orthologue hits |
| `BLAST_MIN_QCOV` | `80` | Minimum query coverage (%) |
| `PRIMER_MIN_LEN` | `18` | Minimum primer length (bp) |
| `PRIMER_MAX_LEN` | `25` | Maximum primer length (bp) |
| `PRIMER_TARGET_TM` | `60.0` | Target primer Tm (°C, nearest-neighbour, 50mM Na⁺, 250nM oligo) |
| `PRIMER_MAX_MISMATCHES` | `1` | Maximum mismatches allowed per primer between species |
| `CORE_MIN_BP` | `70` | Minimum divergent core size (bp) |
| `CORE_MAX_BP` | `150` | Maximum divergent core size (bp) |
| `CORE_MAX_IDENTITY` | `85` | Maximum % identity in core to be called divergent |
| `LOCUS_MIN_BP` | `180` | Minimum total locus size: primer_L + core + primer_R (bp) |

## Output files

### `marker_candidates.tsv`

Tab-separated table of all candidates, sorted by core identity (most divergent first):

| Column | Description |
|---|---|
| `rank` | Rank of parent gene pair by BLAST identity |
| `qseqid` / `sseqid` | Gene IDs from genome 1 / genome 2 |
| `q_product` | Annotated gene function (from mRNA track) |
| `gene_pident` | % identity of the full gene alignment |
| `gene_qlen` / `gene_slen` | Gene lengths (bp) |
| `left_primer_seq` | Left primer sequence (genome 1) |
| `left_primer_len` | Left primer length (bp) |
| `left_primer_tm` | Left primer Tm (°C) |
| `core_size_bp` | Divergent core size (bp) |
| `core_id` | % identity of the core region |
| `right_primer_seq` | Right primer sequence (genome 1) |
| `right_primer_len` | Right primer length (bp) |
| `right_primer_tm` | Right primer Tm (°C) |
| `total_locus_bp` | Total locus size (bp) |
| `core_q_seq` / `core_s_seq` | Core sequence from genome 1 / genome 2 |
| `q_locus_start` / `q_locus_end` | Locus coordinates in genome 1 gene |
| `s_locus_start` / `s_locus_end` | Locus coordinates in genome 2 gene |

### `marker_candidates.fasta`

Paired FASTA sequences for each candidate — one entry per species per locus (primer + core + primer), suitable for loading into an alignment viewer.

### `run_report.txt`

Plain-text record of all parameters and result counts for reproducibility.

## Tm calculation

Primer melting temperatures are calculated using the nearest-neighbour method (SantaLucia 1998) with the following conditions:
- Salt: 50 mM Na⁺
- Oligo concentration: 250 nM

## Notes

- Gene sequences include introns. The divergent "core" detected by IntronSpy is expected to correspond to an intronic region; candidates should be verified against the GFF annotation.
- Primers may contain up to `PRIMER_MAX_MISMATCHES` mismatches between the two species — these positions should be checked before ordering oligos.
- BLAST identity filtering (`BLAST_MIN_IDENTITY`–`BLAST_MAX_IDENTITY`) targets moderately conserved orthologues. Highly conserved housekeeping genes (>97%) are excluded by default as their introns tend to be equally conserved.
