# IRMA-core "Read-Stats" README

## Motivation and Goals

Many bioinformatics tools provide basic statistics alongiside an operation, such
as `irma-core` `sampler`'s `--verbose` output, or `trimmer`'s read length
counts output. Within a pipeline, or for diagnostic purposes, this standalone
process can produce a statistical summary of FASTQ data without performing other
operations.

## Usage

`read-stats` reads one or two FASTQ (or `.gz` compressed FASTQ) inputs and
reports basic sequence statistics.

```bash
irma-core read-stats <FASTQ_INPUT> [FASTQ_INPUT2] [--lengths-path <CSV>] [--stats-path <TXT>]
```

When two inputs are provided, they are read independently. The statistics will
be output for each file independently as well as the files together.

## Stats report

By default, the report prints to standard output. Use `--stats-path` to write it
to a `.txt` file. Each input's section includes:

- Read count
- Total bases
- Minimum, maximum, median, and mean read length
- GC-base count and GC percentage
- Base counts for all nucleotide bases (including ambiguous IUPAC bases)

Lowercase bases are converted to uppercase, `U` is counted as `T`, and any other
character is counted as `N`. GC percentage is the number of unambiguous `G` and
`C` bases, as well as `S` bases, the IUPAC ambiguous base for `G` or `C` divided
by all observed sequence characters.

## Read-length counts

Pass `--lengths-path` to write the aggregate read-length distribution across all
inputs. It uses the same CSV format as `trimmer` and will only include lengths
that had a nonzero amount of reads. For example:

```csv
length,count
35,702
36,36
37,2
```
