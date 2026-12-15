# CellGemma Audit: When Order & Loss Checks Miss Broken Donor Joins

[Watch on YouTube](https://youtu.be/mqsvwC9OHnc) · [Interactive demo](https://patrickiben.github.io/cellgemma-matching-bounds/education/CellGemma_Interactive_Lab.html) · [Educational companion (PDF)](CellGemma_Companion.pdf)

Select a timestamp to play that chapter. This transcript follows the narration, with numbers and technical terms written out for reading.

## [00:00](https://youtu.be/mqsvwC9OHnc?t=0) Two Questions Before You Deploy

Once a biological foundation model moves from benchmark correlations into real experimental planning, labs run into two awkward questions. First, does running the model on each individual donor actually change what you decide to measure? Second, if donor labels got scrambled in a database join, would standard accuracy checks or order-agreement checks even catch it?

## [00:23](https://youtu.be/mqsvwC9OHnc?t=23) The 40-Hour T-Cell Decision

Here's the concrete laboratory test. 40 hours into a 5-day T-cell experiment, suppose your lab can afford just one expression profile per donor, either naive or memory cells, to forecast day-5 response across 65 donors from the 2022 Soskic cohort. Both the no-vector baseline and the CellGemma selector already share the static Parse lookup table, isolating what individual embeddings add. Keep three fixed boundaries in view throughout: this is an exploratory retrospective audit conditioned on fitted costs without clinical claims, swapping vectors probes database-join errors rather than causal biology, and pretraining overlap for this controlled-access cohort remains unresolved.

## [01:09](https://youtu.be/mqsvwC9OHnc?t=69) Error Scale & Six Surprises

Now look across the error scale on those exact same 65 donors. Buying any 40-hour profile gives a clear jump over early data alone. Yet adding each donor's CellGemma vector nudges full-release error by just three ten-thousandths of a log2 unit, tying a constant training-mean vector down to the last digit. Meanwhile, under a stricter cell definition, a simple static rule that always picks memory cells beats every fitted model on the board. Let's test the three traps hiding underneath those numbers.

## [01:42](https://youtu.be/mqsvwC9OHnc?t=102) Trap 1: Two Safes, One Master Key

First up is the Source-1 Collision Sandbox. Think of two locked safes that can both be opened only by the exact same master key. On the full release, adding vectors changed just two donors out of 65, rows 8 and 11 in one batch, and across all 842 wrong-donor swaps, only Donor 1 flipped either choice. Click Worst 1-to-1. The top link snaps red, erasing row 8, yet because a 1-to-1 shuffle can hand Donor 1 to only one recipient, row 11 stays safe, guaranteeing every complete mismatch still beats the baseline.

Even wilder, click Typical 9/11 unchanged. In 9 out of 11 complete shuffles, Donor 1 lands harmlessly on one of the other nine donors, leaving all 65 lab orders completely untouched. Only a copy-paste bug breaks that shield: click Duplicate Bug to copy Donor 1 onto both rows, and watch both links turn red as the gain drops straight to zero. Better yet, feeding every donor one constant training-mean vector keeps all 65 choices identical, and appending an all-zero ridge block alone reproduces nearly two-thirds of the gain through simple shrinkage.

## [03:00](https://youtu.be/mqsvwC9OHnc?t=180) Trap 2: The Rival Runner Catches Up

That first sandbox scrambled donor vectors. Now match every donor properly, and scroll down to the second pairing inside our two-stage simulator: how 40-hour forecast errors pair up with day-5 errors. Imagine watching only your lead runner and celebrating because their stride never falters, while missing a tiny tailwind that pushes the rival right up beside them. Click 1.2%, then nudge the slider just past 1.3% to 1.4%. The baseline flips on both rows and catches up completely, dropping the net advantage to zero while every CellGemma choice stays frozen.

Slide past 11.5% to 11.8%, and row 39 finally flips the augmented model itself, turning the minimum gain slightly negative. Under the witness pairings shown here, all 65 CellGemma orders hold steady up to 11.5%, though other pairings can move individual rows earlier, and flipping both models together on one row takes over 27%. Watching your new model alone misses how fragile its lead over the baseline really is.

## [04:12](https://youtu.be/mqsvwC9OHnc?t=252) Trap 3: Negative Control & Decoupling

So far we've stayed on the full cell release, where the comparison table shows the constant training-mean vector tying the matched model down to the last digit. Now click Viewer Subset to test a stricter cell definition on those exact same 65 donors, and the story flips upside down. Overall, adding vectors slightly increases error, and the gold bar at the bottom shows a static always-memory rule beating every fitted model on the table. That makes the viewer subset a clean negative control: even here, restoring individual donor vectors changes eight choices and recovers error over the training mean. Meanwhile, across over 114,000 mismatch patterns, only about 1 in 15,000 keeps every order fixed, yet more than 28% still match or beat the matched model's score.

## [05:05](https://youtu.be/mqsvwC9OHnc?t=305) Exact 2^54 Integer Certification

How do we know none of these sharp thresholds come from floating-point rounding drift? Look at the binary64 precision check in Appendix A. Every one of the stored positive simulated losses across both cell definitions sits comfortably above one quarter. Under IEEE floating-point arithmetic, any number at or above one quarter steps in exact multiples of 2^-54. Multiplying every stored loss by 2^54 turns the entire cost matrix into exact whole integers, certifying every assignment bound, dual witness, and rational threshold with zero rounding error, while upstream neural encoding and ridge fitting themselves remain floating-point.

## [05:50](https://youtu.be/mqsvwC9OHnc?t=350) The 4-Step Lab Audit Checklist

Putting all three traps together gives any lab a 4-step audit before running a biological foundation model on every new donor. First, verify donor IDs directly instead of trusting lower error or matching orders. Second, price individual inference on a fixed fit using the training-mean vector before paying for encoder runs. Third, run cheap structural controls up front, including zero-block ridge scaling, local weighting, and static baselines. Fourth, stress-test simulator error pairings on both models together, and when you can only audit half your records, use Theorem 5's oscillation bound to pick the most informative split.

## [06:33](https://youtu.be/mqsvwC9OHnc?t=393) Verify Offline in Under a Second

You can try every interactive experiment right in your browser, read the open-access preprint, or verify the combinatorial bounds offline in under a second with one standard-library Python command, all from the links in the description below. Thanks for watching.
