# Concise Study Guide & Transfer Workbook: The Value of Matching CellGemma Representations to Donors

> Companion edition aligned with the author preprint 'The value of matching CellGemma representations to donors: Sharp bounds for measurement selection in T-cell forecasting' (Patrick Iben, 13 December 2026). All empirical bounds come from an exploratory retrospective evaluation on 65 development donors from Soskic et al. (2022) and CellGemma E4B (revision 6212145).

## Plain-English Visual Glossary

- **Retrospective evaluation:** Scoring alternative measurement choices on already-collected data where both 40-hour profiles were measured, so either option can be hidden and judged against the exact same day-five outcome.
- **Mean absolute error (MAE):** The average absolute gap between predicted and observed log2 expression change across all 252 gene-population entries (126 immune-panel genes in naive and memory cells).
- **Parse decoder mean-shift prior:** A static lookup table of average expression shifts supplied with CellGemma's Parse decoder. Because it needs zero neural-network inference, sharing it across both models isolates running the encoder per donor.
- **Residual-replay simulator:** A two-stage world model that creates synthetic 40-hour and day-five futures by adding cross-fitted training prediction errors back onto fitted regression forecasts.
- **Frozen nondetection rule:** A fixed decision rule that scores naive and memory cells by their 16-hour fraction of zero-count panel genes and shifts scores by 0.05 in the direction of a nonzero simulated margin.
- **Open donor:** A donor whose initial nondetection gap is strictly smaller than 0.10 (twice the 0.05 step), allowing a nonzero simulated margin to flip the final choice (57 donors in the full release; 63 in the viewer subset).
- **Training-mean query (T_mu):** A diagnostic selector that holds the fitted augmented model completely fixed and replaces only each held-out donor's hidden vector pair by the outer training mean.
- **Complete mismatch (derangement):** A one-to-one shuffle within each processing group in which zero donors receive their own hidden vector pair.
- **Source collision and prefix rank:** When multiple winning donors can only be flipped back to the comparator by the exact same donor's vector, any one-to-one permutation can erase at most one of them (prefix rank 1).
- **Epsilon-contaminated residual law:** A mixture putting weight (1 - epsilon) on true 40-hour/day-five error pairings and weight epsilon on an alternative group-preserving pairing. It measures a simulator assumption, never donor mislabeling.
- **Viewer subset:** The stricter 651,650-cell definition matching the five public Sanger visualization files, acting as a second cell definition and a negative control for overall model fit.
- **Exact 2^54 integer scaling:** Because every stored binary64 simulated loss exceeds 0.25 = 2^-2, multiplying by 2^54 produces exact integers with zero rounding error during primal-dual assignment certification.
- **Cycle-cover width (R_U):** The worst-case range width of an unverified k-row subset U over all equal-size column sets V, computed as a maximum-weight cycle cover with zero-weight column loops.
- **Balanced-cut oscillation score (J_A):** A fast pairwise oscillation upper bound on R_U whose worst-case ratio is sharply bounded by rho_k = 2*floor(k^2/4)/k (exact when k = 2).

## Headline Numbers at a Glance (Full Release vs. Viewer Subset)

| Quantity (65 Development Donors) | Full Sanger Release | Viewer Subset |
|---|---:|---:|
| Cells included / Open donors under rule (2) | 713,403 / 57 | 651,650 / 63 |
| Early measurements only (day-five MAE) | 0.583885 | 0.540882 |
| Ungated fair coin (day-five MAE) | 0.577513 | 0.532884 |
| Pooled without hidden vectors (T0) | 0.577080 | 0.532556 |
| Pooled training mean at prediction (T_mu) | 0.576765 | 0.532883 |
| Pooled matched vectors (T1) | 0.576765 | 0.532615 |
| Best gated constant policy | 0.576976 (naive) | 0.531928 (memory) |
| Overall gain R(T0) - R(T1) | +0.000316 | -0.000059 |
| Matching recovery R(T_mu) - R(T1) | 0.000000 (0 flips) | +0.000268 (8 flips) |
| Complete mismatch min / mean / max gain | 0.000113 / 0.000287 / 0.000316 | -0.001988 / -0.000350 / 0.001552 |
| Complete mismatches preserving all 65 choices | 81.82% (9/11) | 0.0067% (~1/15,000) |
| Complete mismatches >= matched T1 performance | 81.82% | 28.06% |

## Ten Self-Contained Lessons

### Lesson 1: The 40-Hour Laboratory Budget Choice and What We Measure

**Manuscript:** Abstract, Section 1, and Section 2.1 (Lines 53-82; Passages 1-10)

**What happens here:** Soskic et al. (2022) measured both naive and memory CD4+ T cells across four time stages: unstimulated reference, 16 hours, 40 hours, and day five. After connecting culture batches sharing a donor, sample, or plate and requiring at least 100 cells in every stratum, 81 of 106 donors qualified. Two connected groups (16 donors) stay untouched as a confirmation holdout, leaving six development groups (sizes 12, 6, 21, 15, 6, and 5; total 65 donors). At 40 hours, the investigator can afford only one profile: naive (action 0) or memory (action 1). Shared downstream predictors forecast day-five log2 expression change across 252 gene-population entries (126 immune-panel genes per population), yielding two observed mean absolute errors per donor.

**Plain-English picture:** Think of a lab choosing between two diagnostic assays halfway through a five-day experiment. Because the archived study already ran both assays on every donor, we can hide either one, score the exact day-five mistake of both choices, and test whether paying to run a large foundation model per donor actually picks better measurements.

**Do not accidentally conclude:** Do not confuse the value of buying any 40-hour measurement (cutting error by 0.006372 over early data alone) with the marginal value of using CellGemma hidden vectors to decide which population to measure (0.000316).

**Self-check:** Suppose a donor has observed day-five MAE 0.560 if you measure naive cells and 0.547 if you measure memory cells. If T0 picks naive and T1 picks memory, what is that donor's single-donor gain, and how much does it add to the 65-donor cohort mean?

**Answer:** The donor gain is 0.560 - 0.547 = 0.013, which contributes 0.013 / 65 = 0.000200 to the 65-donor cohort mean.

### Lesson 2: What CellGemma Supplies and How the Frozen Rule Decides

**Manuscript:** Sections 2.2 and 2.3 (Lines 84-111; Passages 11-14)

**What happens here:** The no-vector comparator T0 uses five input blocks: reference expression, 16-hour response, 18 immune gene-set means, a normalized reference ranking, and a Parse-shifted ranking. Sharing the static Parse decoder mean-shift table across T0 and T1 requires zero neural-network inference and cleanly isolates running CellGemma E4B per donor. T1 adds a concatenated pair of 2,560-dimensional layer-42 hidden vectors h_i. A two-stage kernel ridge world model replays cross-fitted residuals u_r and v_t to score simulated loss differences C_rt. The frozen rule scores each population by its 16-hour fraction of zero-count panel genes and shifts scores by eta = 0.05 (clipped to [0, 1]) whenever the simulated margin d is nonzero, flipping any open donor whose initial gap e_i is below 2*eta = 0.10 (57 full release; 63 viewer subset).

**Plain-English picture:** Before seeing day five, the selector runs dress rehearsals using past prediction mistakes from other batches. If those rehearsals lean toward memory cells and the donor's 16-hour gene-detection tie is close enough to nudge, the frozen rule flips the order.

**Do not accidentally conclude:** Do not think clipping at 0 or 1 creates boundary ties that block overtaking, or that exact equality e_i = 0.10 happens on this panel: 0.10 times 126 genes equals 12.6, which is never an integer.

**Self-check:** At 16 hours, a donor has 20 zero-count panel genes in naive cells and 10 in memory cells out of 126 genes. Is this donor open or closed under eta = 0.05?

**Answer:** The initial gap is (20 - 10) / 126 = 10 / 126 = 0.0794, which is strictly smaller than 2*eta = 0.10, so the donor is open and any positive simulated margin flips the order to memory.

### Lesson 3: Separating Fit Changes from Matching via T_mu and Proposition 1

**Manuscript:** Section 3.1 (Lines 113-146; Passages 15-16)

**What happens here:** Adding hidden vectors alters both the fitted kernel regressions and the features passed at prediction time. Holding the fitted T1 regressions fixed and replacing only each held-out donor's vector pair by the outer training mean defines T_mu, yielding the exact identity R(T0) - R(T1) = [R(T0) - R(T_mu)] + [R(T_mu) - R(T1)]. Because a mean vector may lie outside real encoder outputs, we also evaluate every within-group complete mismatch (derangement sigma(i) != i) using the pre-outcome substitution matrix Gamma_ij = L_i(T0(i)) - L_i(a_ij). Proposition 1 proves the worst complete mismatch G_- and best G_+ solve independent forbidden-diagonal linear assignments per group, certified by duals u_i + v_j <= Gamma_ij, while the uniform mismatch mean averages each group's off-diagonal entries with weight 1/(n_G - 1).

**Plain-English picture:** Think of testing whether personalized tailoring matters in a suit: first try giving everyone the average size from the same workshop (T_mu), then try scrambling real customers' suits within every delivery batch so nobody gets their own (complete mismatch).

**Do not accidentally conclude:** Do not mistake R(T_mu) - R(T1) = 0 for proof that hidden vectors played no role during training: the centered hidden block still enters the training Gram matrix and cross-fitted residuals.

**Self-check:** In a single group of 5 donors, under a uniform complete mismatch (derangement), what exact probability weight does each off-diagonal entry Gamma_ij carry in the uniform mismatch mean?

**Answer:** By relabeling symmetry in Proposition 1, every donor receives each of the 4 other donors' vectors with equal probability 1 / (5 - 1) = 1/4 = 0.25.

### Lesson 4: Source Collisions (Theorem 2) and Exact Mismatch Counting (Proposition 3)

**Manuscript:** Sections 3.2 and 3.3 (Lines 148-186; Passages 17-19)

**What happens here:** Suppose a subset S of winning rows in a group of size m would each lose positive gain w_i when given a vector from their erasing set E_i. Theorem 2 proves that whenever |S| <= m - 2, any matching of susceptible rows to distinct erasing sources extends cleanly to a full derangement because Hall's condition always holds on the two or more remaining rows. Sorting weights descending and applying greedy augmenting paths gives the exact worst-case group erasure sum (w_k - w_{k+1})*chi_k, where prefix rank chi_k is the largest count among the top k rows matchable to distinct erasing sources. All susceptible gains vanish together if and only if Hall's condition holds on S. Proposition 3 then uses rook inclusion-exclusion with complement marking to count exact changed-action sets across all derangements.

**Plain-English picture:** Imagine two locked safes that can both be opened only by the exact same master key. If a burglar must distribute keys one per safe without copying keys, at most one safe can be opened at a time, so the smaller treasure is automatically protected.

**Do not accidentally conclude:** Do not apply Theorem 2's prefix-rank formula when |S| = m - 1: with 3 labels and E_1 = {2}, E_2 = {1}, matching rows 1 and 2 traps row 3 on its own forbidden diagonal, making joint erasure impossible even though Hall holds on S.

**Self-check:** In a 12-donor group, two susceptible rows have savings w_1 = 0.013 and w_2 = 0.007, and both have erasing set E_1 = E_2 = {1}. What are chi_1, chi_2, and the largest possible group erasure under any complete mismatch?

**Answer:** Both rows share one erasing source, so chi_1 = 1 and chi_2 = 1. Theorem 2 gives (0.013 - 0.007)*1 + 0.007*1 = 0.013, leaving the 0.007 saving intact.

### Lesson 5: Full-Release Findings: Two Winners, Source 1, and Nine-Elevenths Invariance

**Manuscript:** Section 4.1 (Lines 188-237; Passages 20-22)

**What happens here:** On the full Sanger release, taking a 40-hour measurement chosen by an ungated fair coin (0.577513, midpoint of ungated always-naive 0.577210 and ungated always-memory 0.577816) cuts error by 0.006372 relative to early-only forecasting (0.583885). Pooled T1 (0.576765) improves on T0 (0.577080) by 0.000316 from unrounded means, driven solely by rows 8 and 11 in the 12-donor group (savings 0.013158 and 0.007357). Across 907 evaluated recipient-source pairs (842 substitutions), only donor 1 flips either row (margins -0.000516 and -0.000662; every other source stays strictly positive). By Theorem 2, E_8 = E_11 = {1} forces G_- = w_11/65 = 0.000113 across 100% of complete mismatches, uniform mismatch mean 10/11 of matched gain (0.000287), and 9/11 (81.82%) preserving all 65 measurement orders.

**Plain-English picture:** Out of 842 possible wrong-donor swaps across the whole study, only two swaps change a single lab order, and both require donor 1's vector. In nine out of eleven complete within-group shuffles, donor 1 lands harmlessly on one of the nine insensitive donors and every single measurement order looks identical.

**Do not accidentally conclude:** Do not assume this floor survives copy-paste bugs: duplicating donor 1's vector onto both rows 8 and 11 erases both gains. Also note that gated always-naive (0.576976) already beat T0 (0.577080).

**Self-check:** In Table 2, row 8 has margin +0.001111 with its own pair, -0.000516 with row 1's pair, and minimum +0.000673 over all other sources. Why does that prove E_8 = {1}?

**Answer:** Because every source in the 12-donor group except row 1 yields a strictly positive margin (>= +0.000673), keeping the memory choice; only row 1 yields a negative margin (-0.000516) and flips row 8 back to naive.

### Lesson 6: The Viewer Subset Negative Control and Non-Vector Explanations

**Manuscript:** Sections 4.2 and 4.3 (Lines 239-270; Passages 23-26)

**What happens here:** On the full release, both the training mean T_mu and local weighting without vectors preserved all 65 choices (0.576765). Appending an all-zero block to p averaged blocks multiplies training and query kernels by p/(p+1), algebraically raising the unit ridge penalty to (p+1)/p; on T0, that alone flipped row 8 for 0.576878 loss (64% of the gain). Gaussian random blocks matched all 65 choices in 13 of 20 exploratory refits, while composed forecasts (+0.006093) and direct ridge selectors worsened with vectors. On the 651,650-cell viewer subset, T1 had higher overall error than T0 (-0.000059) and gated always-memory (0.531928) beat every learned selector, yet restoring individual vectors changed 8 choices and recovered +0.000268 over T_mu (+0.000291 over mean mismatch). Across 114,688 changed-decision patterns, only 0.0067% preserved all choices yet 28.06% matched or beat T1's loss.

**Plain-English picture:** On the full release, simple mathematical shrinkage without biology mimics most of the gain. On the viewer subset, the learned model as a whole loses to a static always-memory rule, acting like a clean negative control that still proves the audit isolates individual vector-matching gains.

**Do not accidentally conclude:** Do not read the viewer subset's +0.000268 recovery as evidence that T1 is the best policy there: always proposing memory cells (0.531928) still outperformed every learned selector in Table 1.

**Self-check:** Why does adding an all-zero input block to a 5-block averaged-kernel ridge model with unit penalty change predictions at all?

**Answer:** Averaging across 6 blocks instead of 5 multiplies both training and query kernels by 5/6, which is algebraically identical to raising the unit ridge penalty from 1 to 6/5 = 1.2.

### Lesson 7: The Second Matching: Residual-Pairing Fragility and Theorem 4

**Manuscript:** Section 5 (Lines 272-331; Passages 27-31)

**What happens here:** Restoring all 65 correct hidden vectors exposes a second matching inside the world model: pairing each training donor's 40-hour error u_r with its day-five error v_r. Under a common marginal-preserving law P_eps = (1 - eps)*delta_id + eps*P across all folds and both models, each individual margin moves linearly and crosses zero at tau = |d|/|d_* - d|. Theorem 4 uses LP duality on the 2D convex hull of single-permutation pairs (X, Y) to derive the exact minimax threshold 1/kappa for reversing both models on one row simultaneously, requiring at most two permutations. On the full release, T0 flips first at tau_8 = 1.173% and tau_11 = 1.305% (versus 9.213% and 1.548% for T1). At 1.4%, one permutation makes all 65 T0 choices match T1 while every T1 order stays frozen, dropping gain to 0. Joint reversal needs over 58.117% (row 8) or 27.611% (row 11), while row 39 becomes the first agreeing row to turn gain negative above tau_39 = 11.523% (-0.000092 through 12%).

**Plain-English picture:** Imagine watching only your lead runner and celebrating because their stride never falters, while missing that a tiny 1.3% tailwind pushes the rival runner right beside them so the lead vanishes.

**Do not accidentally conclude:** Do not interpret 1.305% as a fraction of misidentified donors: epsilon measures an assumption shift inside the residual-replay simulator, not donor labeling error.

**Self-check:** Using Table 4, what is the exact minimum mean gain at epsilon = 1.2%, epsilon = 1.4%, and epsilon = 12.0%?

**Answer:** At 1.2% (between 1.173% and 1.305%), minimum gain is +0.000113; at 1.4% (between 1.305% and 11.523%), it is 0; at 12.0% (above 11.523%), it is -0.000092.

### Lesson 8: Practical Guidance, Extrapolation Limits, and Data Provenance

**Manuscript:** Section 6 and Appendix A (Lines 333-370; Passages 32-37)

**What happens here:** Because storing one training-mean vector per fold reproduces all 65 full-release choices, this task gives no standalone reason to run CellGemma E4B per donor. Appendix A documents every upstream dataset and model specification: the 713,403-cell / 23,537-feature combined Sanger matrix (14,544 matrix-vs-metadata count differences resolved by using the matrix) versus the 651,650-cell viewer union; the 126 matched genes from Iben's 132-gene consilience-engine immune panel; normalization of 15,915 coding genes to Parse depth 52,998 and extraction after all 42 transformer layers of google/cellgemma-e4b (revision 6212145) in the official cell-sentence residual prompt; and why prior exposure of Soskic et al. (2022) remains unresolved alongside task extrapolation. Finally, because all 176,136 positive simulated losses exceed 0.3788 (full) and 0.3875 (viewer), both above 1/4, scaling binary64 values by 2^54 produces exact integers.

**Plain-English picture:** Good science keeps the ledger open: every cell-count gap, prompt format, model revision, unresolved pretraining question, and exact floating-point bit bound is placed directly on the table.

**Do not accidentally conclude:** Do not treat exact 2^54 integer scaling as certifying the upstream neural network or regressions: encoding and fitting used floating-point arithmetic, while integer scaling certifies the combinatorial bounds on stored loss matrices.

**Self-check:** Why does every binary64 number above 0.25 = 2^-2 become an exact integer when multiplied by 2^54?

**Answer:** IEEE 754 binary64 has 53 bits of significand precision, so for numbers >= 2^-2 the spacing between adjacent representable floats is at least 2^-2 * 2^-52 = 2^-54; multiplying by 2^54 eliminates all fractional bits.

### Lesson 9: Partial Residual Verification and Sharp Oscillation Ratios (Appendix B.1)

**Manuscript:** Appendix B.1 (Lines 372-412; Passages 38-40)

**What happens here:** When an investigator verifies all rows outside a k-row subset U, the remaining unverified columns form an unknown k-element set V. The worst-case range width R_U = max_{|V|=k} D(U, V) requires both extreme bijections to share V and solves via a maximum-weight cycle cover (forward arcs +C_ij, reverse arcs -C_ij, zero-weight column loops). Theorem 5 bounds R_U <= B_U <= A_U <= rho_k * R_U using pairwise row oscillations omega_it = osc_j(C_ij - C_tj). Dual potentials (alpha_i, beta_i, phi_j, psi_j), weak duality forcing min_j z_j = 0 when m > k, truncation to [0, z_j], and a height-straddling bound of at most floor(k^2/4) unordered pairs establish rho_k = 2*floor(k^2/4)/k. Cyclic and spike constructions attain both extremes, a 2k x 2k two-block family proves selection sharpness for k > 2 (exact at k = 2), and an explicit predictor construction realizes all ratios under absolute loss.

**Plain-English picture:** Instead of solving a heavy optimization for every candidate verification plan, you can measure how wildly each pair of rows disagrees across columns. Theorem 5 proves that quick pairwise score can never overshoot the exact worst-case width by more than rho_k.

**Do not accidentally conclude:** Do not mistake the absolute-loss realizability construction for a realistic biological model: it is a mathematical existence proof placing no constraint on predictors beyond observation structure.

**Self-check:** Evaluate rho_k = 2*floor(k^2/4)/k for k = 2, k = 3, and k = 4.

**Answer:** At k = 2, rho_2 = 2*1/2 = 1 (exact). At k = 3, rho_3 = 2*2/3 = 4/3. At k = 4, rho_4 = 2*4/4 = 2.

### Lesson 10: Half-Split Benchmarks, Interval Projection, and Open Provenance

**Manuscript:** Appendix B.2 and Declarations (Lines 414-453; Passages 41-46)

**What happens here:** Splitting each training group into two halves and flipping one fair coin yields expected remaining width at most J_R <= J_B <= J_A, where minimizing J_A on equal halves equals maximizing a balanced cut with oscillation weights. Across 344 candidate splits and 39,216 intervals (81,796 query-group-subset evaluations) for T1 on the 57 open full-release donors, ranking by J_A and J_R cut realized width by 5.49% and 5.41% over uniform selection (fixing 858 and 865 of 4,560 actions), whereas ten adapted trial-design criteria raised width by 0.19%. On each fold's top trial-design split (114 open query-side pairs), projecting catmech 1.0.2 normal-model estimates onto proved closed feasible intervals cut MAE from 0.003225 to 0.003066 (improving 21 of 114 estimates), beating row-mean substitution (0.006768) and OLS (0.003268). Closing declarations document zero external funding, no competing interests, MIT-licensed data-free verification scripts, and transparent AI-tool attribution with sole human responsibility.

**Plain-English picture:** If you can only audit half the records in each batch, pick the half that splits the strongest pairwise disagreements across sides rather than balancing generic covariates, then clip any imputed guess back inside the mathematically proved fence.

**Do not accidentally conclude:** Do not expect projection to improve direct row-mean substitution: row-mean substitution already fell inside the feasible interval (0.006768 unchanged), so clipping only helps estimates that overshoot proved boundaries.

**Self-check:** Why can clipping an external estimate x onto a proved closed feasible interval [L, U] containing the true margin m* never increase absolute error |x - m*|?

**Answer:** Because L <= m* <= U, whenever x > U we have |U - m*| = U - m* < x - m* = |x - m*|, symmetrically when x < L, and estimates already inside [L, U] do not move.

## Five Core Mechanisms Every Reader Should Master

1. **Source-1 collision and one-to-one exclusivity (Theorem 2, Table 2):** In the 12-donor group, only donor 1 flips row 8 (-0.000516) or row 11 (-0.000662). Because a complete mismatch is a one-to-one derangement, donor 1 can land on at most one recipient (prefix rank 1), protecting at least w_11/65 = 0.000113 across 100% of mismatches and preserving all 65 choices in 9/11 of them.

2. **Zero-block ridge scaling artifact (Section 4.3):** Appending an all-zero block to p averaged block kernels multiplies both training and query kernels by p/(p+1), algebraically identical to raising the unit ridge penalty to (p+1)/p. That shrinkage alone flipped row 8 to memory (0.576878 loss, 64% of the total full-release gain).

3. **Comparator-driven residual-pairing fragility (Theorem 4, Table 4):** Under a common epsilon-contaminated law on training residual pairs, T0 flips at tau_8 = 1.173% and tau_11 = 1.305% while T1 holds until 9.213% and 1.548%. Just above 1.305%, T0 matches T1 with every T1 order untouched, proving that monitoring only the preferred model misses loss of advantage.

4. **Orders preserved versus performance preserved (Table 3, Viewer Subset):** On the viewer subset, reassigning vectors produced 114,688 distinct changed-decision sets: only 0.0067% preserved all 65 orders, yet 28.06% matched or beat T1's loss, and restoring individual vectors recovered +0.000268 over T_mu even while static always-memory (0.531928) beat every learned selector.

5. **Exact 2^54 integrality and sharp rho_k oscillation cuts (Appendices A.2 & B):** All 176,136 positive simulated losses exceed 0.3788 and 0.3875 (above 1/4 = 2^-2), making 2^54-scaled losses exact integers. Theorem 5 proves the balanced-cut oscillation average A_U stays sharply within factor rho_k = 2*floor(k^2/4)/k of cycle-cover width R_U, cutting realized width by 5.49%.

## Global Nonclaims (Hold Across the Entire Study and Companion)

- **NC1.** All reported gains, bounds, and stability thresholds come from an exploratory retrospective evaluation on 65 development donors conditioned on fitted costs, without sampling uncertainty or prospective clinical validation.
- **NC2.** Reassigning hidden vectors across donors probes sensitivity to record-join errors under a fixed fitted model; it does not measure a causal effect of gene expression or test conditional independence.
- **NC3.** The residual-pairing contamination weight measures an assumption change inside the two-stage residual-replay simulator and has no interpretation as a fraction of misidentified donors.
- **NC4.** Exact integer-cost certificates apply to the stored floating-point loss matrices after encoding and estimation; both CellGemma encoding and regression fitting themselves used floating-point arithmetic.
- **NC5.** Prior exposure of the Soskic et al. (2022) cohort during CellGemma pretraining remains unresolved because the CellGemma report does not enumerate every pretraining dataset, and applying the encoder to this activation task involves extrapolation.
- **NC6.** The small full-release gain on this retrospective measurement task and input encoding does not establish that CellGemma representations lack value for other tasks, cell-sentence interfaces, or donor cohorts.

## Locked 12-Item Transfer Assessment, Answer Keys, and Teach-Back Rubric

Passing thresholds: at least 10/12 overall, 4/4 BOUNDARY items, at least 3/4 TRANSFER items, and 4/4 on the one-sentence teach-back rubric.

**Q01 (CORE).** On the full Sanger release, why did every single complete within-group mismatch still outperform the no-vector comparator T0 by at least 0.000113, and why did 9/11 of all complete mismatches keep all 65 measurement orders unchanged?

*Answer key:* Only two donors (rows 8 and 11, both in the 12-donor processing group) differed between T0 and T1, with loss savings of 0.013158 and 0.007357. Out of 842 within-group substitutions, only receiving row 1's hidden vector reversed either choice (E_8 = E_11 = {1}). Because a one-to-one derangement can send row 1's vector to at most one recipient among the 11 other donors in that group, at most one gain can be erased (leaving at least w_11/65 = 0.000113), and the 9/11 derangements that send row 1 elsewhere preserve all 65 orders.

**Q02 (CORE).** Explain the two-term attribution decomposition R(T0) - R(T1) = [R(T0) - R(T_mu)] + [R(T_mu) - R(T1)] and contrast its values on the full Sanger release versus the viewer subset.

*Answer key:* T_mu keeps the fitted T1 regressions fixed and replaces only the held-out query hidden vector by the outer training mean, separating fitting/scaling effects (first term) from restoring individual donor vectors (second term). On the full release, R(T0) - R(T_mu) = +0.000316 and R(T_mu) - R(T1) = 0 (all 65 orders stay identical). On the viewer subset, the overall difference is negative (-0.000059), splitting into -0.000327 from constant-input fit changes plus +0.000268 recovered across 8 changed choices when individual vectors are restored.

**Q03 (CORE).** How can a weight just above 1.305% on an alternative forecast-error pairing erase the entire 0.000316 full-release gain even when every single T1 choice stays fixed and every donor has its correct hidden vector?

*Answer key:* Under an epsilon-contaminated law on within-group residual pairs, the same pairing applies to both T0 and T1. T0's simulated margins on rows 8 and 11 are much closer to zero than T1's, flipping at tau_8 = 1.173% and tau_11 = 1.305% (versus 9.213% and 1.548% for T1). Just above 1.305% (for example at 1.4%), a single common permutation flips T0 to memory on both rows 8 and 11 while leaving all 65 T1 choices unchanged, so both models order identical measurements and the advantage drops to zero.

**Q04 (CORE).** Why does Theorem 2 require the condition |S| <= m - 2 on the number of susceptible rows in a group of size m, and what breaks when |S| = m - 1?

*Answer key:* Theorem 2 guarantees that any partial matching from susceptible rows to distinct erasing sources can be completed to a valid derangement of the remaining unmatched rows and columns. When at least two rows and two columns remain (|S| <= m - 2), Hall's condition always holds because each row forbids at most its own diagonal and any two rows jointly see every remaining column. When |S| = m - 1 (for example m = 3 with E_1 = {2} and E_2 = {1}), matching rows 1 and 2 to columns 2 and 1 leaves only row 3 and column 3, forcing a forbidden fixed point.

**Q05 (BOUNDARY).** A colleague reads the abstract and says: 'This study proves that 1.305% of donors in the Sanger dataset are mislabeled, and that CellGemma representations are useless for biology.' Identify the exact scientific boundary violations in both halves of that claim.

*Answer key:* First (NC3), the 1.305% weight epsilon measures an adversarial mixture weight on an alternative pairing of 40-hour and day-five training residuals inside the two-stage residual-replay simulator; it has no interpretation as a fraction of misidentified donors. Second (NC1 and NC6), the 0.000316 full-release gain is an exploratory retrospective finding for one specific frozen 40-hour measurement rule and rank-list prompt encoding on 65 development donors without sampling uncertainty; it does not establish that CellGemma representations lack value across other tasks, interfaces, or cohorts.

**Q06 (BOUNDARY).** Does permuting CellGemma hidden vectors across donors within processing groups test whether gene expression causally drives day-five outcomes or whether hidden vectors are conditionally independent of expression?

*Answer key:* No (NC2). Because hidden vectors are computed from each donor's ranked early gene lists, pairing one donor's early features with another donor's hidden vector moves queries off the training support (Hooker et al.). Within-group reassignment probes only how a fixed fitted selector reacts to one-to-one record-join errors at prediction time; it neither estimates a causal effect of expression nor tests conditional independence.

**Q07 (BOUNDARY).** What exactly is certified with zero rounding error by the 2^54 binary64 integer-scaling step, and what parts of the study still rely on floating-point arithmetic or unresolved upstream provenance?

*Answer key:* Because all 176,136 positive simulated losses in both cell definitions exceed 0.3788 and 0.3875 (comfortably above 1/4 = 2^-2), multiplying every stored binary64 loss by 2^54 yields an exact integer, making the subsequent assignment bounds, dual certificates, and rational thresholds exact for the stored matrices (NC4). However, upstream CellGemma E4B encoding and kernel ridge regression estimation still used floating-point arithmetic, and prior exposure of Soskic et al. (2022) in CellGemma's unenumerated pretraining corpora remains unresolved alongside task extrapolation (NC5).

**Q08 (BOUNDARY).** On the viewer subset, restoring individual donor vectors recovered 0.000268 MAE relative to T_mu. Why can we NOT conclude from this that the learned T1 selector is the best measurement policy on the viewer subset?

*Answer key:* On the viewer subset, the augmented model T1 had higher overall error (0.532615) than the comparator T0 (0.532556), and simply proposing memory cells under the frozen rule achieved 0.531928 mean loss, beating every learned selector in Table 1. The viewer subset therefore serves as a negative control for overall model fit: it shows that the bounds isolate the marginal effect of matching representations even when the underlying decision rule or cell definition leaves a static baseline ahead of every learned model (NC1).

**Q09 (TRANSFER).** Suppose a proteomics laboratory adds a foundation-model embedding block to a 5-block ridge selector, observes a small decision gain on 3 donors in one batch of 10, and finds that all 3 decisions flip back only when given donor 4's embedding. What happens under (a) every one-to-one batch shuffle and (b) a bug that duplicates donor 4's embedding across the whole batch?

*Answer key:* (a) Under every one-to-one within-batch derangement, donor 4's embedding can land on at most one of the 3 sensitive donors (prefix rank chi_k = 1 for all k <= 3, with |S| = 3 <= 10 - 2 = 8). So at most the single largest saving can be erased, leaving at least the sum of the two smaller savings positive, and 6/9 (two-thirds) of derangements keep all decisions unchanged. (b) Allowing duplicates breaks one-to-one exclusivity: copying donor 4's embedding onto all 3 recipients erases all three gains simultaneously, showing why Theorem 2's floor depends strictly on one-to-one permutations.

**Q10 (TRANSFER).** A team adds a new 512-dimensional protein embedding block to an existing 4-block kernel ridge model that averages block kernels with unit ridge penalty, and sees two improved decisions. Name the two cheap controls from this paper they should run before concluding the embedding contains donor-specific biological signal.

*Answer key:* First, run the zero-block control: appending an all-zero block to 4 blocks scales both training and query kernels by 4/5, which is mathematically identical to raising the unit ridge penalty from 1 to 5/4, checking whether shrinkage alone produced the flips. Second, hold the fitted model fixed and substitute the outer training mean embedding T_mu at query time (and optionally run local weighting without embeddings plus Gaussian random-block refits) to test whether individual donor embeddings change any orders beyond the constant-input fit.

**Q11 (TRANSFER).** An investigator can afford to audit only half of the residual pairs in each training batch of a two-stage world model. Using Appendix B's Theorem 5 and half-split results, how should they pick which half to verify, and what can they do with a normal-model imputation of the unverified half?

*Answer key:* Rank candidate half-splits by the assignment-based criterion J_R or the oscillation balanced-cut score J_A rather than covariate-only trial-design criteria (in Appendix B, J_A and J_R cut realized interval width by 5.49% and 5.41% and fixed 858 and 865 of 4,560 actions, while Theorem 5 guarantees A_U is within factor rho_k = 2*floor(k^2/4)/k of R_U and exact at k = 2). Then project any normal-model estimate (such as catmech) onto the proved closed feasible interval for each mask: because the true margin lies inside the interval, projection can never increase absolute error and strictly reduced error on 21 of 114 open pairs.

**Q12 (TRANSFER).** A clinical bioinformatics pipeline runs a two-stage selector with donor embeddings and wants to detect both broken donor-embedding joins and fragile simulator assumptions. Why is checking overall accuracy or even exact order agreement of the augmented model insufficient, and what two-step audit should they put in place?

*Answer key:* As both analyses show, overall accuracy can stay positive across 100% of complete mismatches (full release) or match/beat the true model on 28.06% of broken joins (viewer subset), while exact order agreement still misses 9/11 of complete mismatches on the full release; meanwhile checking only the augmented model misses advantage loss caused when the comparator flips under a tiny 1.305% residual-pairing shift. The team should (1) verify donor-to-vector identities directly rather than inferring join integrity from downstream performance or orders, and (2) hold the fit fixed to test training-mean substitution T_mu alongside common-law residual stability on both comparator and augmented selectors.

### One-Sentence Teach-Back Rubric (4/4 Required)

- **CLAIM:** States the core finding accurately (on 65 development donors, the 0.000316 full-release gain survives every complete within-group mismatch via a source-1 collision, yet vanishes above 1.305% alternative residual-pairing weight while T1 choices stay fixed).
- **EVIDENCE:** Distinguishes analytic bounds and exact integer-cost certificates from exploratory retrospective empirical findings conditioned on fitted costs.
- **BOUNDARY:** Preserves at least two core boundaries (no sampling uncertainty or causal claim, epsilon is a simulator assumption rather than donor misidentification, or unresolved pretraining overlap and extrapolation).
- **TRANSFER:** Applies the audit lesson to a new pipeline (verify donor identities directly, then hold the fit fixed and test the training-mean vector before paying for per-donor encoder inference).

## Complete 46-Passage Sequential Map

- **Passage 1.** Abstract part 1: the 65-donor task, the 0.000316 gain, and the constant-input controls *(Lines 53-56; MODELED LOCKED)*
- **Passage 2.** Abstract part 2: sharp mismatch bounds, the 1.305% pairing fragility, the viewer subset, and keywords *(Lines 55-59; MODELED LOCKED)*
- **Passage 3.** Introduction: the 40-hour laboratory budget choice and retrospective hiding *(Lines 62-64; SCOPE)*
- **Passage 4.** Target estimand, shared Parse prior, and why fit changes confound feature attribution *(Lines 66-66; DEFINITION)*
- **Passage 5.** Why average variable-switching importance misses worst-case join errors and source collisions *(Lines 68-68; INTERPRETIVE)*
- **Passage 6.** Preview of the two contrasting cell definitions and the encoder-retention question *(Lines 70-70; MODELED LOCKED)*
- **Passage 7.** Roadmap of the study: linear assignment, exact counts, residual pairings, and partial verification *(Lines 72-72; SCOPE)*
- **Passage 8.** Section 2.1 part 1: pseudobulk population profiles and the three time horizons *(Lines 74-78; DEFINITION)*
- **Passage 9.** Normalization, the 252-entry day-five outcome, and the two observed action losses *(Lines 80-80; DEFINITION)*
- **Passage 10.** Donor eligibility, connected culture batches, the 16-donor holdout, and the 65-donor split *(Lines 82-82; MEASURED DATED)*
- **Passage 11.** Section 2.2 part 1: the five comparator input blocks and why the Parse mean-shift prior is shared *(Lines 84-86; DEFINITION)*
- **Passage 12.** Section 2.2 part 2: extracting the 2,560-dimensional CellGemma E4B hidden-vector pair *(Lines 88-88; DEFINITION)*
- **Passage 13.** Section 2.3 part 1: two-stage residual-replay simulation and simulated loss difference *(Lines 90-101; DEFINITION)*
- **Passage 14.** Section 2.3 part 2: the frozen nondetection rule, score clipping, and open donors *(Lines 103-111; ANALYTIC)*
- **Passage 15.** Section 3.1 part 1: decomposing overall gain with the training-mean query *(Lines 113-123; ANALYTIC)*
- **Passage 16.** Section 3.1 part 2: substitution matrix Gamma, complete mismatches, and Proposition 1 *(Lines 125-146; ANALYTIC)*
- **Passage 17.** Section 3.2 part 1: susceptible rows, erasing sets, and Theorem 2 *(Lines 148-160; ANALYTIC)*
- **Passage 18.** Section 3.2 part 2: proving Theorem 2 via Hall extension, greedy augmentation, and the m=3 counterexample *(Lines 161-167; ANALYTIC)*
- **Passage 19.** Section 3.3: exact derangement counting by inclusion-exclusion (Proposition 3) *(Lines 169-186; ANALYTIC)*
- **Passage 20.** Section 4.1 part 1: full-release baselines, constant policies, and Table 1 walkthrough *(Lines 188-211; MODELED LOCKED)*
- **Passage 21.** The two winning donors (rows 8 and 11) and group-constant raw recommendations *(Lines 213-215; MODELED LOCKED)*
- **Passage 22.** The 907 combinations, source-1 collision (Table 2), and why 9/11 of mismatches keep every order *(Lines 217-237; MODELED LOCKED)*
- **Passage 23.** Section 4.2 part 1: the viewer subset paradox and the constant-baseline negative control *(Lines 239-243; MODELED LOCKED)*
- **Passage 24.** Section 4.2 part 2: complete mismatch distributions across both cell definitions (Table 3) *(Lines 245-264; MODELED LOCKED)*
- **Passage 25.** Section 4.3 part 1: zero-block ridge scaling, local weighting, and random-block refits *(Lines 266-268; MODELED LOCKED)*
- **Passage 26.** Section 4.3 part 2: composed forecast error, direct ridge selectors, and eta sensitivity *(Lines 270-270; MODELED LOCKED)*
- **Passage 27.** Section 5 opening: the second matching between 40-hour and day-five training errors *(Lines 272-281; DEFINITION)*
- **Passage 28.** Section 5.1 part 1: single-action stability thresholds and setting up joint reversal *(Lines 283-287; ANALYTIC)*
- **Passage 29.** Section 5.1 part 2: Theorem 4 (minimax joint reversal, tie boundary, and two-vertex mixtures) *(Lines 289-303; ANALYTIC)*
- **Passage 30.** Section 5.2 part 1: exact switch thresholds across rows 8, 11, 39, and 52 *(Lines 305-311; MODELED LOCKED)*
- **Passage 31.** Section 5.2 part 2: piecewise minimum gain (Table 4) and comparator-driven advantage loss *(Lines 313-331; MODELED LOCKED)*
- **Passage 32.** Section 6 part 1: practical implications, viewer negative control, and permutation extrapolation limits *(Lines 333-337; INTERPRETIVE)*
- **Passage 33.** Section 6 part 2: study limitations, prespecification checklist, and laboratory audit protocol *(Lines 339-343; SCOPE)*
- **Passage 34.** Appendix A.1: reconstructing the two Sanger cell definitions and documenting count discrepancies *(Lines 351-359; MEASURED DATED)*
- **Passage 35.** Appendix A.2 part 1: the 126-gene immune panel and exploratory status *(Lines 361-363; MEASURED DATED)*
- **Passage 36.** Appendix A.2 part 2: CellGemma E4B prompt format, layer-42 extraction, extrapolation, and pretraining overlap *(Lines 365-365; MEASURED DATED)*
- **Passage 37.** Appendix A.2 part 3: block ridge regression, local weights, and exact 2^54 binary64 integrality *(Lines 367-370; ANALYTIC)*
- **Passage 38.** Appendix B.1 part 1: partial residual verification, cycle-cover width R_U, and oscillation scores *(Lines 372-382; ANALYTIC)*
- **Passage 39.** Appendix B.1 part 2: Theorem 5 (sharp oscillation approximation factor rho_k) and its dual proof *(Lines 384-408; ANALYTIC)*
- **Passage 40.** Appendix B.1 part 3: selection-factor sharpness and absolute-loss realizability *(Lines 410-412; ANALYTIC)*
- **Passage 41.** Appendix B.2 part 1: half-split verification criteria J_R, J_B, J_A and balanced-cut equivalence *(Lines 414-416; ANALYTIC)*
- **Passage 42.** Appendix B.2 part 2: generating 344 candidate splits and adapting ten trial-design criteria *(Lines 418-422; DEFINITION)*
- **Passage 43.** Appendix B.2 part 3: partial-verification benchmark results (Table B1) and width reductions *(Lines 424-440; MODELED LOCKED)*
- **Passage 44.** Appendix B.2 part 4: projecting catmech 1.0.2 normal-model margin estimates onto feasible intervals *(Lines 442-442; MODELED LOCKED)*
- **Passage 45.** Statements and declarations: funding, competing interests, and data-free reproducibility release *(Lines 444-450; SCOPE)*
- **Passage 46.** Transparent disclosure of AI-assisted tools and sole human author responsibility *(Lines 452-453; SCOPE)*
