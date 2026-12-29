# The value of matching CellGemma representations to donors

**Every donor can be matched to the wrong record while all 65 laboratory orders stay the same.** In the full-release analysis, **81.82%** of permitted complete mismatches preserved every order. With a different definition of which cells to include for the same donors, that share fell to **0.0067%**.

These percentages give every permitted assignment equal weight. They measure what a check of the final decisions can miss. The frequency of real matching errors remains unknown. In the interactive lab, change the pairings and see which decisions move.

**[YouTube tutorial](https://youtu.be/mqsvwC9OHnc)** · **[Educational companion (PDF)](https://github.com/patrickiben/cellgemma-matching-bounds/blob/main/education/CellGemma_Companion.pdf)** · [Interactive demo](https://patrickiben.github.io/cellgemma-matching-bounds/education/CellGemma_Interactive_Lab.html) · [Chapters and transcript](https://github.com/patrickiben/cellgemma-matching-bounds/blob/main/education/CellGemma_Transcript.md)

<a href="https://youtu.be/mqsvwC9OHnc"><img src="https://raw.githubusercontent.com/patrickiben/cellgemma-matching-bounds/main/education/CellGemma_YouTube_Thumbnail.png" width="448" alt="Watch CellGemma Audit: When Order &amp; Loss Checks Miss Broken Donor Joins"></a>

Patrick Iben · Author preprint · 13 December 2026 · [doi:10.5281/zenodo.25182171](https://doi.org/10.5281/zenodo.25182171) (concept [doi:10.5281/zenodo.25175975](https://doi.org/10.5281/zenodo.25175975))

[Paper](CellGemma_matching_preprint.pdf) · [Source](CellGemma_matching_preprint.tex) · [Aggregate results](RESULTS.json) · [All 21 inputs](INPUTS.md) · [License](LICENSE)

[One-page summary](education/CellGemma_One_Pager.pdf) · [Study guide](education/CellGemma_Study_Guide.pdf) · [All teaching materials](education/README.md)

A laboratory can order one 40-hour T-cell profile per donor. In the main development analysis, using a stored pair of mean training vectors in each fold gave the same orders as computing individual CellGemma vectors for all 65 donors. Every possible complete mismatch within processing groups still outperformed the comparator. The two gains both depended on one source for their reversal. A one-to-one reassignment could spend that source only once.

| Change in day-five mean absolute error, positive for improvement | Full release | Viewer subset |
|---|---:|---:|
| Adding the hidden block, including refitting | +0.000316 | −0.000059 |
| Same fit, mean training pair at prediction | +0.000316 | −0.000327 |
| Restoring each donor’s pair in that fit | 0 | +0.000268 |
| Orders changed by restoring the pair | 0 | 8 |
| Complete mismatches preserving all orders | 81.82% | 0.0067% |

Both selectors already use the Parse prior. The same development donors appear in both columns. They are two definitions of cell membership, with different fitted models and outcomes. All probabilities count permissible assignments equally. There is no estimate of the incidence of real record errors. The study cannot establish a prospective recommendation to skip inference.

## Start with the 1-second mathematical verification

From this directory, run the following with Python 3.11 or later. This requires **no donor records, no CellGemma weights, and no third-party Python packages** (standard library only; runs in under one second).

```sh
python3 -IB example.py
```

`example.py` verifies the exact combinatorial and rational layer conditional on the stored loss savings in `RESULTS.json` and the reversal sets in Table 2. A dynamic-programming recursion over unused columns counts all 176,214,841 derangements in the group of 12, certifies exact fractions 1/11, 1/11, and 9/11 for the three attainable gains, confirms that giving the two recipients distinct erasing sources makes a zero gain feasible, and checks Theorem 2's prefix-rank formula against brute-force enumeration across all 3,674 nonempty erasing-set configurations with 3 to 5 labels and 1 through m−2 susceptible rows. (All 9 verification scripts fail loudly if invoked under `python3 -O`.) To regenerate the fitted models, CellGemma embeddings, decisions, and `RESULTS.json` from scratch on raw public inputs, run the full reconstruction below (~32 minutes on Apple Silicon).

## Rebuild the study

The starting points are the public processed matrix, metadata, viewer membership files, immune panel and pretrained checkpoint. No derived embeddings, predictions, decisions or assignment costs are supplied as computational inputs. The reference hashes constrain the run to the analyzed version. The study does not include upstream sequencing, cell processing or pretraining.

Use an Apple Silicon Mac with Metal, the macOS sandbox utility, Xcode command-line tools, curl, jq, uv with CPython 3.13.14 available offline, and CRAN R 4.6.0 at /usr/local/bin/Rscript. The pinned MLX wheels are built for macOS 27, so use macOS 27 or later. `rebuild.sh` records the environment with the first `python3` on `PATH`, which must be Python 3.11 or later; the macOS system `/usr/bin/python3` (3.9) fails at that step. Use an unused canonical directory name on a mounted volume with at least 65 GiB free, preferably more. The build creates that directory. Check [R prerequisites](reconstruction/Rpackages.csv), including TDA 1.9.4, jsonlite 2.0.0, Rcpp and RcppArmadillo. Install them in the R framework library, not a personal library under /Users, because the build sandbox denies reads under /Users. The study builds the included catmech 1.0.2 source. The [Python versions](reconstruction/requirements-mac.txt) and wheel hashes are pinned. Host tools, Apple libraries and R dependencies remain prerequisites. The reference host ran macOS 27.0.1, Apple clang 21.0.0 and uv 0.13.5. Keep the output private. It contains donor-level materials and run paths.

Use a new path each time. The mounted volume below is an example. Run from the directory containing this README. The first source mode downloads the public inputs. Use the source terms and ensure the files are available to you.

```sh
set -eu
x=/Volumes/Untitled/CellGemma_new_01
/bin/bash reconstruction/rebuild.sh --check
/bin/bash reconstruction/rebuild.sh --fetch "$x"
/bin/bash finish.sh "$x" "$x-report"
/bin/bash faults.sh "$x" "$x-report" "$x-faults"
cmp RESULTS.json "$x-report/tables/RESULTS.json"
```

If the original 21 files are already on disk in the layout in [INPUTS.md](INPUTS.md), use this alternative in a new destination. The local test used this mode. It still creates a fresh Python environment, compiles the native code, reads and aggregates the matrix again, computes all 260 inputs through the checkpoint, refits the models, solves the assignments and runs the controls. Dependency installation uses the network.

```sh
set -eu
x=/Volumes/Untitled/CellGemma_new_02
roots=/Volumes/Untitled/CellGemma_reproduction_20261213/roots
/bin/bash reconstruction/rebuild.sh "--from=$roots" "$x"
/bin/bash finish.sh "$x" "$x-report"
/bin/bash faults.sh "$x" "$x-report" "$x-faults"
cmp RESULTS.json "$x-report/tables/RESULTS.json"
```

The reconstruction directory is a preserved version of the underlying study. Its [historical notes](reconstruction/RUN.md) describe the earlier paper and the testing state at that time. Its paper.py uses the earlier numbering. Use this README, finish.sh and the following map for this version. The supplementary analysis runs after the isolated native stages and uses ordinary local Python processes with isolated imports. The native-stage sandbox and the postprocessing checks have different scope.

### Where to inspect the new run

The study tree below is relative to `$x/compute`. Attribution files are relative to `$x-report/attribution`.

| Claim | Inspect |
|---|---|
| Population, stratum eligibility, grouping and viewer join | Study `study/cohort_checks.json`, `study/membership.json`, `study/split.json`, `study/contract.json`. The original five H5ADs define membership only. |
| CellGemma inputs and model outputs | Study `data/early` and `data/filtered/early`. Within each, match the 130 files to `done.json`. The fitter verifies the ranked prompts against the tokens and feature bytes. |
| Table 1 and the training mean | Study `study/{main,view}/decisions.csv`, `observations.npz`, `features.npz`. Attribution `refit/{main,view}.json` and `paths/{main,view}.json`. The independent refit starts with features, the split and the contract. |
| Table 2 and the two reversals | Attribution `refit/main.json`. Check recipient rows 8 and 11, column 1, all remaining columns, observed losses and the gate. Row numbers start at zero. |
| Table 3 and all complete mismatches | Attribution `paths/{main,view}.json` under `certificates.no_self`, `bounds/audit.json`, `counts/{main,view}.json` and `counter/count-check.json`. The alternative named `any` permits correct matches. |
| Table 4, including ties | Study `study/main/stress`, `envelope.json` and attribution `qc/thresholds.json`. These permutations concern residual pairing in training groups. Their weight is distinct from the fraction of changed donor joins. |
| Table B1, design and projection | Study `crt`, `calculation`, `audit`, `partial.csv` and attribution `qc/checks.json`. See the unrounded fractions before computing reductions. |
| Diagnostics and final values | Study `study/main/controls.json`, `$x/log`, `$x/tests/rejected.json`, `$x-reader/plan.json`, `$x-report/tables/trace.json` and `$x-report/tables/RESULTS.json`. |

The two numerical implementations use different routes. [replacement.py](analysis/replacement.py) refits the regressions and evaluates each substituted query. [linkage.py](analysis/linkage.py) independently propagates changes through saved trajectories and compares the signs and magnitudes. [verify_bounds.py](analysis/verify_bounds.py) checks all allowed inequalities, the chosen permutations and their objectives using integer arithmetic. [count_switches.py](analysis/count_switches.py) uses inclusion–exclusion. [verify_counts.py](analysis/verify_counts.py) checks all simultaneous event counts by dynamic programming on source sets and a different completion recurrence. The [results checker](results.py) binds the outputs and compares numerical columns with the five LaTeX tables, including the gain column of Table 4. Its interval witnesses are checked by the underlying study.

A change to the platform, library, order of arithmetic or source release can change a fitted value. Exact rational certification begins with the stored binary losses. It cannot guarantee identical floating-point fits across platforms. Keep a failed directory and its logs. A different hash requires investigation and a separately identified result. Editing a pin would defeat this test.

## Failure tests

The reconstruction deliberately challenges eleven cases, including missing weights and counts, altered prompts and a one-bit change of precision in a loss. The attribution checks challenge a changed margin, an invalid dual, a self-match, wrong simultaneous counts with the correct total, and an altered table digit. The separate faults.sh command removes a required feature file, swaps the two definitions, alters the file and reverses the sign of a decisive margin on disposable copies. It requires a specific failure in each case. An exit status alone is insufficient.

## Recheck the row identifiers, design weights and Theorem 4

After rebuilding, use the same absolute study path in `x` as above. Run this optional check from the directory containing this README. Use a new output name for each pass. Keep these outputs with the study.

```sh
(
  set -euC
  here=$(pwd -P)
  "$x/tools/env/bin/python" -IB "$here/analysis/launch.py" \
    --reviewed "$here/verification.py" 295903c240f18ae09c53e7f7a0a7a692802ff6911856fb5de3c0a6302b9c617f \
    --record "$x-verification.dispatch" --protect root -- \
    "$here/verification.py" "$x/compute" > "$x-verification.txt"
  head -n 11 "$x-verification.txt"
)
```

The common key is `dev_id` in `$x/compute/study/main/decisions.csv` and `$x/compute/study/view/decisions.csv`. Use the column, starting at zero. The CSV header and line numbers have no role in that key. The reconstruction creates both files in [analysis.py](reconstruction/analysis.py) from the same development split. The identifiers refer to the analysis, independently of the source filenames.

[verification.py](verification.py) recomputes the final trial design weights from the reference and candidate matrices in `crt`, compares each rank with both the assignment files and `calculation/scores.json`, and reports the effect of changing just the final exponent while keeping the matrices fixed. Expect 4, 1, 3, 3, 3 and 1 replacements among the six sets of 40 retained candidates. The last line holds the full ranks and weights. It also checks the two strict thresholds from the extrema in `study/main/stress/radii.json`. Reconstruct the assignment certificates as described above before interpreting the extrema.

The small exact test of Theorem 4 compares a planar hull calculation with minimization of the maximum of the affine functions on the unit interval. It covers all 2,516 nonempty sets of up to four distinct vertices on the grid with coordinates from −1 to 2. These examples challenge the proof, which is given in the paper. They do not exhaust all finite sets.

## Typeset in a new folder

The standalone preprint uses standard LaTeX `article` class with `newtxtext`/`newtxmath` (TeX Live 2025, zero publisher class dependencies and zero external figures). These commands reproduce `CellGemma_matching_preprint.pdf` deterministically:

```sh
set -eu
work=$(mktemp -d)
cp CellGemma_matching_preprint.tex "$work/"
(
  cd "$work"
  export SOURCE_DATE_EPOCH=1797199200 FORCE_SOURCE_DATE=1 TZ=UTC LC_ALL=C
  for n in 1 2 3
  do
    pdflatex -no-shell-escape -halt-on-error -interaction=nonstopmode -recorder CellGemma_matching_preprint.tex > "pass-$n.txt"
    cp CellGemma_matching_preprint.log "pass-$n.log"
  done
)
printf '%s\n' "$work/CellGemma_matching_preprint.pdf"
```

This repository redistributes zero donor-level records and zero CellGemma checkpoint weights; see [LICENSE](LICENSE) (MIT for code, CC BY 4.0 for preprint text) and [INPUTS.md](INPUTS.md) for upstream terms (`google/cellgemma-e4b` is licensed under Apache 2.0).

## Educational companion suite (`education/`)

The [`education/`](education/README.md) folder ships a 46-passage plain-language educational companion suite locked by SHA-256 to `CellGemma_matching_preprint.tex` ([`education/G14_MANIFEST.json`](education/G14_MANIFEST.json)):

- **Interactive Learning Studio:** [`education/CellGemma_Interactive_Lab.html`](https://patrickiben.github.io/cellgemma-matching-bounds/education/CellGemma_Interactive_Lab.html) (offline single-file HTML5 studio with Source-1 Collision Sandbox, residual-pairing slider, Full-vs.-Viewer comparator, 12-item transfer quiz, and searchable 46-passage reader)
- **One-Page Case Study & Decision Sheet:** [`education/CellGemma_One_Pager.pdf`](education/CellGemma_One_Pager.pdf) (`1` page)
- **General-Audience Slide Deck:** [`education/CellGemma_Slides.pdf`](education/CellGemma_Slides.pdf) (`16` widescreen 16:9 frames)
- **Concise Study Guide & Transfer Workbook:** [`education/CellGemma_Study_Guide.pdf`](education/CellGemma_Study_Guide.pdf) (`16` pages; Markdown in [`education/CellGemma_Study_Guide.md`](education/CellGemma_Study_Guide.md))
- **Complete Reading Companion & Interleaved Edition:** [`education/CellGemma_Companion.pdf`](education/CellGemma_Companion.pdf) (`47` pages; canonical source [`education/CellGemma_Companion.md`](education/CellGemma_Companion.md)) and [`education/CellGemma_Companion_Interleaved.pdf`](education/CellGemma_Companion_Interleaved.pdf) (`65` pages pairing each compiled manuscript excerpt with its plain-language walkthrough)


## Rows discussed in the paper

The IDs in Tables 2 and 4 use the shared `dev_id` from the two decision files. This key is assigned after the development split and starts at zero. The manuscript and the worked example provide the evidence used in the full-release counting argument. The files provide the other fitted margins and observed losses if you want to inspect or re-estimate them.

| dev_id | Role in the full-release analysis |
|---:|---|
| 1 | The only source of substitute vectors that can reverse either beneficial measurement choice. Its vectors can go to one recipient in a one-to-one reassignment. |
| 8 and 11 | The two recipients for whom the original pooled selectors disagree. The comparator chooses naive and the augmented selector chooses memory. Table 2 gives the margins and §4.1 gives both observed savings. |
| 39 | The first initially agreeing recipient that can contribute a loss under the common residual law. The witness switches the augmented selector above its threshold and leaves the comparator on naive. |
| 52 | The next initially agreeing recipient that can switch. Its infimum is 12.153%, above the 12% range reported in Table 4. |

## Trial-design metric mapping

In Appendix B.2, each fold has its own candidate sample and uses inputs available early. These are analogues of the trial design metrics. See [Iben's online resource 2](https://github.com/patrickiben/crt-design-demo/blob/79693010e0084ebc0c1a622542384bbd73b657b7/online_resources/ESM_2.tex) and the exact [R implementation](reconstruction/design.R).

| Source metric | Study column | Adaptation |
|---|---|---|
| Population Balance | `balance` | Weighted norm of the difference of side means on the standardized input features. |
| Wasserstein Distance | `wasser` | Average absolute differences on a grid of marginal quantiles. |
| Density Symmetry | `density` | Relative symmetry of the two sides' means of fourth powers of neighbor radii. |
| Euler Characteristic | `components` | Mean of the two connected-component counts in the threshold graph. |
| Persistence Gap | `h1` | Distance between the two one-dimensional persistence diagrams. |
| Spatial Mixing | `mixing` | Ratio using the difference and sum of asymmetry at the longest scale and at scale 2. |
| Variational Free Energy | `partitionBIC` | A BIC for the regression of detection-gap slack residuals on the fixed processing groups. It is constant across candidate splits and carries zero weight. |
| Contamination AUC | `contam` | Integral of the cross-side asymmetry over the kernel distance scales. |
| Frontier Risk | `frontier` | Integrated proportion of slack mass within a specified distance of the opposite side. |
| Mobility Network Leakage | `flux` | Integrated fraction of the modeled flux crossing the split. |

The trial supplement scored 344 allocations and retained 331 after duplicate merging. This study drew 344 distinct candidates per fold, identifying each split with its complement. The report gives results for the 40 best candidates under each ranking and for uniform selection from all 344.
