# Reconstructing the CellGemma decision study

This directory is the code root. Its companion study inputs are the public Sanger matrix and metadata, the five original viewer files, the published immune panel, and CellGemma E4B at 6212145e0131d3744171739ea5232afc6aaa7c76. The study starts at the public processed count release and the pretrained checkpoint. It covers neither sequencing and upstream cell processing nor training CellGemma. Use the original access and license terms. Do not redistribute donor-level files or weights.

## Rebuild

Use an Apple Silicon Mac with MLX, Metal, the macOS sandbox utility, Xcode command-line tools, curl, uv, CPython 3.13.14 available to uv, and CRAN R 4.6.0 in /usr/local/bin. Use a writable mounted volume with at least 65 GiB available. The tested R libraries include TDA 1.9.4, jsonlite 2.0.0, Rcpp, RcppArmadillo, and the imports in catmech/DESCRIPTION. Rpackages.csv is the actual installed inventory. The scripts build catmech 1.0.2 from its retained source using the R runtime's libgfortran. Python dependencies and wheel hashes are pinned. The operating system, Apple compiler, Metal, R libraries, and runtime are host prerequisites.

From this directory, specify an unused absolute output path on the mounted volume. The example assumes the volume name Untitled. Change only the destination if needed.

```sh
/bin/bash rebuild.sh --check
/bin/bash rebuild.sh --fetch /Volumes/Untitled/CellGemma_new_01
```

For a second reconstruction on the original Mac, the next command uses the verified original releases and checkpoint with a different fresh destination. It still installs Python dependencies and runs inference. Choose one source mode per new run.

```sh
/bin/bash rebuild.sh --from=/Volumes/Untitled/CellGemma_reproduction_20261213/roots /Volumes/Untitled/CellGemma_new_02
```

The script downloads the published inputs or copies just the 21 named files, including a pinned upstream model index. It checks SHA-256 digests. Acquisition uses the network. Native analysis stages run with a fresh home, no network, and denied access to other study folders under /Users and /Volumes. The OS, compiler and package directories remain available. The temporary work area is shared across analysis stages within one experiment. No exhaustive system call trace is claimed. No previous fitted output is a production input. If a download, hash, or library fails, preserve the partial directory and log. Start a fresh directory for a new attempt.

The output contains roots, tools, sources, compute, profiles, and log. The companion folder ending in -reader contains a plan and consumed files for the six downstream stages. Keep these folders private. The full run may produce over 50 GB of local files. No GPU run is needed for an archive check.

## Check the actual local reconstruction

Run this once from the code directory for an offline check of the saved inputs, six recorded processing steps, two sets of fitted costs and four tables. Use a fresh absolute destination each time. This path checks the completed study without running inference.

```sh
x=/Volumes/Untitled/CellGemma_reproduction_20261213
/bin/bash rebuild.sh --audit "$x" "$x/controls/my_check_01"
```

The same checks can be run individually. These commands use a different new destination.

```sh
x=/Volumes/Untitled/CellGemma_reproduction_20261213
py="$x/tools/env/bin/python"
/bin/bash rebuild.sh --verify "$x"
"$py" -IBS check_release.py "$x-reader/plan.json" "$x-reader/members" --run "$x"
"$py" -B paper.py "$x"
"$py" -B challenge.py "$x" "$x/controls/new_reader_01"
```

The challenge destination must be new. The last two commands use the retained results. Neither runs the neural model. The tests reconstruct the 260 cost tensors from retained predictions, paired errors and masked forecasts, re-solve the support problems, verify the integer certificates without a solver, regenerate the four adjacent intervals, and exercise eleven invalid cases. Missing matrix and weight inputs, the wrong branch, a rehashed wrong prompt, swaps, duplicates, truncation, a missing cost tensor, a wrong sign boundary, a wrong objective factor, and a one-ULP cost change must fail. The release checker covers declared byte identities and recorded joins for fit, perturbation, and verification in both branches. It does not observe every file read.

## Evidence by result

| Article | Producer and verification | Retained files relative to compute |
|---|---|---|
| Section 2 | Two C++ parsers, reconcile.py, partition.py, viewer.py, join_views.py, count.py | study/cohort_checks.json, study/split.json, study/membership.json, study/filtered_counts.json |
| Table 1 and controls | extract.py, analysis.py, reader.R, transition_check.py | data/early, data/filtered/early, study/{main,view}/observations.npz, decisions.csv, features.npz, controls.json and control-*.npz |
| Tables 2 and 3 | sensitivity.py, certify.py, hull.py | study/main/paths-*.npz, group residuals, costs.npz, stress, verified.json, envelope.json under compute |
| Table 4 | design.R, exact.py, verify_witness.py, rankcheck.py | crt, calculation including rankings, endpoint files and dual witnesses |
| Projection | audit.py, reference.R | audit/reference.csv, partial.csv |

Read the unrounded ledger before differencing. For the full release, T0 minus T1 is 0.0003156207782532194. The viewer restriction gives −0.00005922791303551658. At 1.4% the baseline changes two choices and the assisted model changes none. At 12% the other witness changes one assisted decision. These are fitted comparisons. Use the rational strings in envelope.json for comparisons involving equality. The integer proof applies to stored binary losses. A change of platform or linear algebra can change those losses. Recompute all decisions and certificates and label a changed fit separately.

## What ran

The original rebuild used fresh download and inference, then ran the component commands with overlapping acquisition and analysis. A later sequential wrapper above packages those stages. Its preflight and root verification ran on the retained files. The full sequential wrapper has not been rerun end to end. The earlier producer and logs remain intact. The revised sensitivity routine stops outside the two measured interior support cases instead of declaring reversal impossible at unit weight. Both measured cases were rerun from retained decision and cost inputs, including all shared assignments. The solver-free checks and regenerated envelope agreed exactly. The separate synthetic example tests the general unit-weight exception. There is no independent cohort replication.
