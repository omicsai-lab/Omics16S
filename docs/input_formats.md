# Input formats

## FASTQ files

- Paired-end FASTQ, gzipped (`.fastq.gz`, `.fq.gz`) or plain, with Phred+33 qualities.
- Files are opened read-only and are never modified, moved or copied, except where cutadapt writes primer-trimmed copies to `work_dir`.

### Discovery by file name

`files.pattern` is a PCRE regular expression applied to the file name, without its folder. It must define the named groups `sample` and `read`. The groups `lane`, `chunk` and `version` are optional. The default pattern matches Illumina names such as:

```
SampleA_S1_L001_R1_001.fastq.gz
SampleA_S1_L001_R2_001.fastq.gz
SampleA_S1_L001_R1_001_trimmed.fastq.gz   (version "trimmed": a secondary version)
```

The `read` group must capture `1`/`2` or `R1`/`R2`. A file whose `version` group is empty belongs to the primary version, `files.primary_version` (default `raw`). Other versions, for example provider-trimmed files, are inventoried and probed in module 02, but are never processed.

An example for names like `run1.sampleX.1.fq.gz`:

```json
"files": { "pattern": "^run1[.](?<sample>[^.]+)[.](?<read>[12])[.]fq[.]gz$" }
```

Pairing groups files by folder, sample, lane, chunk and version. Each sample must have exactly one complete primary pair. Concatenate lanes or chunks beforehand, or list one pair per sample in a sample sheet.

Module 01 lists every file that does not match in `unrecognized_files.csv`, and reports FASTQ files that do not match the pattern as warnings.

## Sample sheet (optional)

The sample sheet is a CSV file (UTF-8) with a header:

| Column | Required | Meaning |
|---|---|---|
| `sample_id` | yes | Unique sample identifier, used as `Sample_ID` in every output. In discovery mode it must equal the `sample` group parsed from the file names. |
| `specimen_id` | no | Biological specimen. Samples sharing a specimen (technical replicates) are flagged and kept as separate rows. |
| `fastq_r1`, `fastq_r2` | no (both or neither) | Explicit file paths, relative to `input_dir` (or to the sheet's folder when `input_dir` is not set), or absolute. |

Additional columns are ignored. Keep clinical or personal data out of the sample sheet; Omics16S needs only identifiers.

## Provider summary files (optional)

When `files.stats_suffix` is set (for example `"_stats.txt"`), a summary file is matched to the FASTQ file with the same stem in the same folder:

```
SampleA_S1_L001_R1_001.fastq.gz  <->  SampleA_S1_L001_R1_001_stats.txt
```

The file must contain whitespace-separated key–value tokens `bases <n> reads <n> readLength <x>`. Missing or non-numeric fields are reported as such and are never replaced by zero.

## Taxonomy reference

The reference is a DADA2 `assignTaxonomy` training FASTA, optionally gzipped. Each header line lists the ranks separated by semicolons:

```
>Bacteria;Phylum;Class;Order;Family;Genus;
ACGT...
```

`taxonomy.ranks` must match the depth of the reference. A reference with species-level headers needs a seventh rank name; the last rank is then treated as the aggregation level. The exclusion rules (`taxonomy.exclude`) refer to rank names and values exactly as they appear in the reference.
