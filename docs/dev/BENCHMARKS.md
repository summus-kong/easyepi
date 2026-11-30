# Scale and biological benchmarks

`docs/PUBLISHING.md` step 7 asks for biological *and* performance evidence before
anyone claims method equivalence, runtime improvements or publication readiness.
`docs/RELIABILITY.md` records that biological agreement existed but had never been
written down, and that no performance numbers existed at all. This page is that
record, with the commands needed to reproduce it.

Two rules govern the numbers below, both borrowed from `scripts/bench_coverage.py`:

* a speed claim is accompanied by an equality check, so "faster" cannot quietly
  mean "different";
* every number names the input, the host and the tool versions, because a
  benchmark without those is an anecdote.

## 1. Biological agreement on a real cohort

The comparison is against ChIPseeker, on a shared gene model, so the only
variable is the labelling logic. Data: three donors (CS13-12383, CS14-12408,
CS16-12997) x four histone marks = twelve peak sets, all on chr1.

Basis: verbatim annotation-string equality; `tss_region` = -3000..3000 around the
TSS, `level` = transcript, `downstream_distance` = 300.

| dataset | peaks | label match | distance match |
| --- | --- | --- | --- |
| CS13-12383_H3K27ac | 2974 | 1.000 | 1.000 |
| CS13-12383_H3K27me3 | 709 | 1.000 | 1.000 |
| CS13-12383_H3K4me1 | 763 | 1.000 | 1.000 |
| CS13-12383_H3K4me3 | 1888 | 1.000 | 1.000 |
| CS14-12408_H3K27ac | 3003 | 1.000 | 1.000 |
| CS14-12408_H3K27me3 | 1212 | 1.000 | 1.000 |
| CS14-12408_H3K4me1 | 2201 | 1.000 | 1.000 |
| CS14-12408_H3K4me3 | 2178 | 1.000 | 1.000 |
| CS16-12997_H3K27ac | 3238 | 1.000 | 1.000 |
| CS16-12997_H3K27me3 | 909 | 1.000 | 1.000 |
| CS16-12997_H3K4me1 | 2484 | 1.000 | 1.000 |
| CS16-12997_H3K4me3 | 2087 | 1.000 | 1.000 |

**Interpretation.** With the same gene model, `easyepi` and ChIPseeker agree on
every annotation string and every distance across 23,646 peaks. This is the
strongest agreement evidence the project has, and it is a *like-for-like* result:
the earlier `annotation_agreement.json` figure of 0.725 for H3K4me3 is not a
contradiction. That run compared against a different gene model (UCSC), and
`heart_agreement.json` (0.917) plus `matrix.json` show the disagreement is
concentrated in Promoter-vs-Intron/Exon calls that follow from the TSS set, not
from the labelling rule. `heart_promoter_diagnosis.json` records 1,772 of 2,071
disagreements as `gtf_tss_within_3kb`, i.e. `easyepi` matched the GTF while
ChIPseeker matched a different transcript.

That distinction matters for how this result should be quoted: it establishes
**implementation equivalence given the same annotation**, not that either tool is
biologically correct. Choosing the TSS set remains the user's decision.

## 2. Runtime and memory on real data

Command:

```
python scripts/bench_scale.py \
    --bam <bench_a10>/subset_bam/H3K4me3.bam \
    --peaks <encode_h3k4me3>/peaks_full/H3K4me3/H3K4me3/H3K4me3_peaks.narrowPeak \
    --chrom chr1 --length 20000000 --workers 1,2,4,8 --repeat 2 \
    --json scale_bench.json
```

Input: `H3K4me3.bam` (795,329 reads on chr1), window chr1:0-20,000,000, bin 25 bp,
MAPQ >= 30. Host: 208 cores, Python 3.11.16. Times are best-of-2.

| workers | seconds | speedup | output | work RSS |
| --- | --- | --- | --- | --- |
| 1 | 0.902 | 1.00x | baseline | +38 MB |
| 2 | 0.483 | 1.87x | identical | +37 MB |
| 4 | 0.234 | 3.85x | identical | +38 MB |
| 8 | 0.213 | 4.24x | identical | +35 MB |

Annotation parse: 43,465 peaks in 0.031 s, +38 MB.

**How to read the memory column.** `work_rss` is the rise from the moment the
process has finished importing (about 130 MB) to its high-water mark during the
work. The absolute peak is reported as well in the JSON, but it is dominated by
import cost and comes back identical across worker counts, so it says nothing
about the workload. An earlier version of this script reported only the absolute
peak; the constant 167.9 MB it printed for every configuration was an artefact,
not a measurement.

The honest summary of the memory result is that **binned depth over 20 Mb costs
about 38 MB regardless of worker count**. That is expected: the chunked design
keeps one bin array plus per-chunk buffers, and the chunks are bounded by
`--chunk-mb`, not by how many workers exist.

**What this does not show.** These are scaling numbers on one chromosome window
of one sample. `RELIABILITY.md` item 9 asks for 100k+ peaks and many samples; that
remains open. No external tool was timed against, so this page makes no claim
that `easyepi` is faster than MACS3, deepTools or any R package.

## 3. ChromHMM state learning: does the port reproduce the jar?

The pure-Python learner (`easyepi/chromhmm_port.py` plus `chromhmm_binarize.py`)
is compared against ChromHMM 1.28 itself. Every fixture feeds the *jar's own*
`BinarizeBed` output to both learners, so binarisation cannot explain a
difference, and both are asked for the same number of states.

Command: `scripts/bench_chromhmm_states.py` (records the jar invocation it used).

### 3.1 States requested, states produced, states used

A state is "used" if it appears in the Viterbi path. ChromHMM emits quiescent
states whose emissions are all near zero, so emission magnitude is not the test.

| marks | requested | jar: emitted / used | port: emitted / used |
| --- | --- | --- | --- |
| 2 | 4 | 4 / 4 | 4 / 4 |
| 2 | 6 | 6 / 6 | 6 / 5 |
| 2 | 8 | 8 / 7 | 8 / 8 |
| 3 | 4 | 4 / 4 | 4 / 4 |
| 3 | 6 | 6 / 6 | 6 / 6 |
| 3 | 8 | 8 / 8 | 8 / 8 |
| 4 | 4 | 4 / 4 | 4 / 4 |
| 4 | 6 | 6 / 6 | 6 / 6 |
| 4 | 8 | 8 / 8 | 8 / 8 |

Both always *emit* exactly the number requested. Which of them the Viterbi path
visits is a property of the fitted solution, not of the interface: at 2 marks the
jar leaves one of eight unvisited and the port leaves one of six unvisited, while
at 3 and 4 marks everything is visited on both sides. That is the same degree of
freedom a different random start would produce, so it is not counted as a
disagreement -- but it is why this table reports *used* counts rather than
claiming the counts are equal.

### 3.2 Is the likelihood the same function?

Scoring each jar model under the port's forward-backward, against the
log-likelihood the jar itself reported for that model:

| marks | states | jar loglik | port loglik | relative diff |
| --- | --- | --- | --- | --- |
| 3 | 4 | -13081.7961 | -13081.7920 | 3.1e-07 |
| 3 | 6 | -8559.4282 | -8606.3440 | 5.5e-03 |
| 3 | 8 | -8577.8535 | -8577.8346 | 2.2e-06 |
| 4 | 4 | -15117.3679 | -15117.3678 | 4.5e-09 |
| 4 | 6 | -11737.8238 | -12091.3933 | 3.0e-02 |
| 4 | 8 | -11790.3144 | -11790.2702 | 3.7e-06 |

Four of six agree to 4e-06 or better -- floating-point accumulation order.
The two that do not are precisely the ones whose jar model contains subnormal
emission probabilities (smallest values `1.5e-323` and `8.1e-293`). Recomputing
those two in pure log space with no floor and no scaling gives the same answer as
the port's scaled recursion to the printed digit, so the recursion is not the
cause: at those magnitudes the jar's own double product has underflowed, and the
number it wrote into `model_N_1.txt` is not the likelihood of the model it wrote
into `emissions_N_1.txt`.

### 3.3 One EM step from the jar's model

Starting from each jar model and taking a single M-step reproduces it, which is
the strongest available statement about the update rule:

| marks | states | max delta emission | max delta transition |
| --- | --- | --- | --- |
| 3 | 4 | 3.4e-06 | 5.5e-05 |
| 3 | 6 | 1.6e-02 | 2.5e-02 |
| 3 | 8 | 1.6e-08 | 1.2e-03 |
| 4 | 4 | 3.9e-06 | 2.7e-06 |
| 4 | 6 | 6.5e-02 | 2.2e-02 |
| 4 | 8 | 3.8e-08 | 1.3e-03 |

The large residuals are the same two underflow fixtures; the jar has not
converged there either (its log-likelihood at 6 states is *worse* than at 4 on
the 3-mark fixture, which EM cannot do from a good solution).

### 3.4 Binarisation

| test | result |
| --- | --- |
| `anchor='start'` vs jar, 2 marks, 25000 bins | 0 differing cells of 50000 |
| `anchor='center'` vs jar, same input | 0 differing cells of 50000 |
| jar `-center` vs jar default, same input | identical |

`-center` is a no-op on BED input: `Preprocessing.java:303` applies it only to
records whose reads have not been extended, which BED input never reaches.

### 3.5 What is not reproduced

Training from a random start. `java.util.Random` is ported bit-exactly
(`java_random.py`, verified against a compiled Java probe), but the jar's
initialiser is not uniform across states: on a 2-mark fixture its converged model
leaves two of four states at `probinit == 0.0`. That is mark-count dependent --
at 3 and 4 marks every requested state is used -- so it belongs to the
initialiser, not the likelihood. Per-parameter values from the Python path must
not be compared against a jar model.

## 4. Tool versions

Recorded alongside the comparison so it can be reproduced or refuted:

```
easyepi        0.6.0 at measurement time (the comparison predates 0.7.0)
python         3.11.16
platform       Linux-4.18.0-513.5.1.el8_9.x86_64-glibc2.28
deepTools      bamCoverage 4.0.0
R              4.5.3
ChIPseeker     1.46.1
csaw           1.44.0
DiffBind       3.20.0
DSS            2.58.0
macs3          unavailable at measurement time (installed later, 3.0.4)
```

The `easyepi` figure is what the comparison actually ran against. Re-running the
biological comparison under 0.7.0 has not been done and is listed as open work.

## Sources

The raw artefacts live outside the repository, under the analysis host's
`bench_a10/` directory:

```
bench_a10/results/verbatim_100.json              twelve-dataset agreement
bench_a10/results/heart_agreement.json           per-dataset label recall
bench_a10/results/heart_promoter_diagnosis.json  why Promoter calls disagreed
bench_a10/results/matrix.json                    agreement under several gene models
bench_a10/results/annotation_agreement.json      ENCODE H3K4me3, UCSC gene model
bench_a10/tool_versions.json                     tool versions above
```

They are not committed because they are regenerated artefacts of a dataset that
does not live in the repository. The commands in sections 1 and 2 are the
reproducible part; the numbers above are what those commands produced.
