# easyepi qc

```bash
easyepi qc --assay atac --bam sample.bam --out qc.json
```

## Options

| flag | required | default | description |
| --- | --- | --- | --- |
| `--bam` | optional |  | BAM file(s); repeatable and/or comma-separated |
| `--bigwig` | optional |  | BigWig signal(s); repeatable and/or comma-separated. Enables assay-level metrics |
| `--peak` | optional |  | BED/narrowPeak(s); repeatable and/or comma-separated. Enables FRiP and peak metrics |
| `--input-dir` | optional |  | folder scanned for *.bam / *.bw / *.bigWig and peak files; each sample becomes <stem>. Saves listing every file by hand |
| `--out` | required |  | path of the JSON report to write; the parent directory must already exist |
| `--hash-inputs` | optional |  | record a SHA-256 for every input file in status.json |
| `--hash-outputs` | optional |  | record a SHA-256 for every output file in status.json |
| `--hash-limit-mb` | optional | `4096` | skip hashing files larger than this many MB (default 4096) |
| `--mito-pattern` | optional |  | regular expression matching mitochondrial contig names, e.g. '^(chr)?M(T)?$'. Required for mitochondrial_fraction: the contig is spelled chrM, MT, chrMT or an accession depending on the reference, and no single spelling is assumed |
| `--tss` | optional |  | TSV of transcription start sites (chrom, tss[, strand]) for TSS enrichment; requires --bam and an ATAC assay |
| `--tss-flank` | optional | `2000` | half-width of the TSS window in bp (default 2000) |
| `--no-html` | optional |  | do not write the self-contained HTML report beside the JSON |
| `--assay` | optional |  | assay label: atac, chip, histone, mnase or methylation; CUT&Tag/CUT&RUN and common synonyms are accepted. Enables the same verdict block as the assay-specific commands |
| `--project` | optional |  | Project TOML or TSV sample manifest |
| `--annotation` | optional |  | GTF/GFF annotation for TSS enrichment |
| `--blacklist` | optional |  | ENCODE-style blacklist BED |
| `--qc-thresholds` | optional |  | JSON file overriding QC warn thresholds |
| `--max-reads` | optional | `200000` | cap on reads inspected per metric (default: 200000) |
| `--verbose` | optional |  | write a detailed log/run.log alongside status.json |
| `--quiet` | optional |  | suppress the progress panel; errors are still reported |
| `--figure-format` | optional |  | Export format for figures; repeat to export several. Default: pdf (vector) |
| `--no-figures` | optional |  | Do not write figures; only tables and JSON are produced |

Generated from the live parser by `scripts/gen_docs.py`.
