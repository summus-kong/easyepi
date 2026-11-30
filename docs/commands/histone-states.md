# easyepi histone-states

```bash
easyepi histone-states --signal H3K4me3=a.bg,H3K27ac=b.bg --chrom chr1 --start 0 --end 5000000 --out states/
```

## Options

| flag | required | default | description |
| --- | --- | --- | --- |
| `--signal` | required |  | repeatable; bedGraph/bigWig-derived signal per mark |
| `--chrom` | required |  | contig name as written in the BAM header, e.g. chr1 |
| `--start` | optional |  | 0-based, inclusive start (default 0) |
| `--end` | required |  | 0-based, exclusive end of the region to segment |
| `--resolution` | optional | `200` | bin size in bp (ChromHMM default 200) |
| `--states` | optional | `6` | number of chromatin states to learn (default 6) |
| `--binarize` | optional | `poisson` | how marks become presence calls: poisson (thresholded bedGraph values) or peaks (BED: every bin the interval covers, matching ChromHMM BinarizeBed -peaks; bedGraph: every overlapped bin); default poisson |
| `--poisson-cutoff` | optional | `[0.0001]` | Poisson TAIL probability per mark (a single value is reused for all marks). A bin is on when its signal exceeds the smallest integer whose Poisson CDF under the mark's mean reaches 1 minus this value, so this is the fraction of bins left on. ChromHMM's -p defaults to 0.0001; values above 0.5 are rejected |
| `--max-iter` | optional | `200` | EM iteration cap for the state model (default 200) |
| `--n-init` | optional | `8` | random HMM restarts; the best log-likelihood wins (default 8) |
| `--seed` | optional |  | random seed for state initialisation (default 0, so reruns agree) |
| `--backend` | optional | `hmmlearn` | state learner. 'hmmlearn' (default) fits hmmlearn.CategoricalHMM to a base-2 encoded observation, the original path; 'chromhmm-python' is a port of ChromHMM's own Baum-Welch with bit-identical binarisation. They do not give comparable parameters -- read docs/RELIABILITY.md before switching mid-project |
| `--convergediff` | optional | `0.001` | absolute log-likelihood change that stops EM; ChromHMM's -d (default 0.001; chromhmm-python only). A negative value disables early stopping, matching the jar |
| `--zero-transition-power` | optional | `8` | transitions below 10**-P become zero, diagonal exempt; ChromHMM's -z (default 8; chromhmm-python only) |
| `--binarize-anchor` | optional | `start` | anchor point of each interval when --binarize peaks; 'start' matches the jar and is bit-identical to it (chromhmm-python only) |
| `--out` | required |  | directory for the state tables, the segment BED and status.json |
| `--verbose` | optional |  | Write detailed logs/run.log |
| `--log-file` | optional |  | Detailed file log path |
| `--quiet` | optional |  | Suppress panel logging |

## Choosing a learner

`--backend hmmlearn` (default) fits `hmmlearn.CategoricalHMM` to a base-2
encoded observation. It is the original path and its outputs are
unchanged.

`--backend chromhmm-python` runs a port of ChromHMM's own Baum-Welch,
taken from the authors' source. Its `BinarizeBed` reproduction is
bit-identical to the Java jar, and one EM step started from a jar model
moves emissions by 1.7e-04. It is **not** numerically identical end to
end: training from a random start lands at a different local optimum
(-4062.10 against the jar's -4063.17 on the reference run). Parameters
from the two backends are therefore not comparable, and a model from
this path must not be diffed against a jar model.

## `--binarize peaks` and input shape

`peaks` mode behaves differently for the two input kinds, and the kind is
detected rather than declared:

- **BED** (4th column is not a number, or fewer than 4 columns): every
  bin the interval covers, from `start // b` to `(end - 1) // b`. This is
  ChromHMM's `BinarizeBed -peaks` rule, verified against the jar: 400
  random 200-2000 bp intervals give 2470 bins, bit-identical to the jar.
  A 1200 bp peak at 200 bp resolution marks seven bins, not one.
- **bedGraph** (4th column parses as a number): the value is folded onto
  every bin the interval overlaps, which is the only sensible reading of
  a continuous track.

`states.json` records which rule ran as `binarisation.<mark>.mode`,
either `peaks-coverage` or `peaks-folded`, with a note.

## Options that only affect `chromhmm-python`

`--convergediff` is ChromHMM's `-d` (absolute log-likelihood change that
stops EM; default 0.001, negative disables early stopping).
`--zero-transition-power` is `-z` (transitions below 10**-P are zeroed,
diagonal exempt; default 8). `--binarize-anchor` is accepted for
parity but is a no-op on BED input: the jar applies `-center` only to
reads that have not been extended, which BED never reaches.

`--n-init` does not apply to `chromhmm-python`: that backend has a single
deterministic start drawn from `java.util.Random(seed)`, matching
`LearnModel -init random`.

Generated from the live parser by `scripts/gen_docs.py`.
