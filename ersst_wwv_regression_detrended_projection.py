"""
ersst_wwv_regression_detrended_projection.py

MATCHED-PERIOD-DETRENDING VARIANT of ersst_wwv_regression.py -- see that
script's own module docstring first; only what differs is documented in
full here, in a new section ("MATCHED-PERIOD DETRENDING VARIANT") inserted
right after the FOUR-STEP METHODOLOGY section below. In one sentence: this
script diagnoses the SST pattern (step 1) from exactly the same 'unfiltered'
(seasonal cycle + 1930-2020 reference-period trend removed) SST field as the
original script, but PROJECTS (step 2) a further-detrended version of that
field instead -- one where each grid cell has ALSO had its own independent
linear+quadratic trend, fit over its own full period of record, removed --
to test how much of the original script's predictive skill (and of the
upward trend visible in both the raw WWV data and its SST-pattern
reconstruction) survives once no trend of any kind, distant-reference or
matched-period, remains in the field being projected.

Companion script to oras5_warm_water_volume.py / plot_warm_water_volume.py.

Downloads NOAA's Extended Reconstructed SST v5 (ERSSTv5, monthly, 2°x2°,
1854-present), removes each grid cell's seasonal cycle plus linear and
quadratic trend (design fit over a 1930-2020 reference period, then applied
across the full record), and uses the resulting SST anomaly field to
diagnose, then test, spatial SST patterns associated with the *rate of
change* (centered time derivative -- build-up/draw-down) of the
warm-water-volume (WWV) anomalies produced by plot_warm_water_volume.py.

WHY THE FINITE DIFFERENCE, NOT WWV ITSELF
-------------------------------------------
Regressing SST against the *level* of a WWV anomaly answers "what SST
pattern goes with the recharged/discharged state." Regressing against its
*centered time derivative* (this script) answers the different, and the
requested, question: "what SST pattern is present while WWV is actively
building up or drawing down" -- the recharge/discharge oscillator mechanism
itself, closer in spirit to regressing SST onto the tendency of an ENSO
recharge index than onto the index's level.

FOUR-STEP METHODOLOGY (diagnose on detrended data, test on the real thing)
----------------------------------------------------------------------------
The point of detrending before diagnosing the spatial pattern is to keep a
generic climate-change-scale warming trend (which is spatially broad and
would otherwise dominate any regression map) from masquerading as the
recharge/discharge SST signature. But the pattern's actual usefulness --
whether it explains real WWV variability, trend included -- has to be
judged against the real, undetrended data. So:

  1. DIAGNOSE THE STRUCTURE ON DETRENDED DATA. Take the WWV anomaly
     series (mean + seasonal cycle already removed by
     plot_warm_water_volume.py -- see wwv_anomaly.csv), remove a linear +
     quadratic trend in time from it (detrend_linear_quadratic()), take
     ITS centered time derivative (centered_diff()), standardize to unit
     std, and regress the (already seasonal+trend-removed, i.e.
     "unfiltered" in the sense of not further detrended for this step)
     ERSST anomaly field onto that detrended-tendency predictor at every
     grid cell (regression_map()). This produces one spatial "structure"
     (a slope map) per WWV region/threshold series, hatched where the
     local regression coefficient isn't significant at ALPHA.

  2. PROJECT THE UNFILTERED SST FIELD ONTO THE STRUCTURE. At every month,
     find the least-squares amplitude of that structure present in the
     (undetrended) SST anomaly field that month -- project_onto_pattern().
     This is exactly how a Principal Component time series is built by
     projecting data onto an EOF pattern, and it produces one PC-like time
     series per structure, in units of "predictor standard deviations."

  3. REGRESS THE ORIGINAL, UNDETRENDED WWV TENDENCY ONTO THAT PC. Take the
     WWV tendency series exactly as plot_warm_water_volume.py wrote it to
     wwv_anomaly_centered_diff.csv -- seasonal cycle removed, but NOT
     detrended, trend and all -- and regress it against the PC time series
     from step 2 (regress_timeseries()).

  4. REPORT THE FRACTION OF VARIANCE EXPLAINED. The r^2 of that regression
     is the fraction of the real (undetrended) WWV tendency's variance the
     diagnosed structure can predict; its p-value tests whether that's
     distinguishable from chance. Both are annotated on each map's subplot
     title and written to ersst_pattern_variance_explained.csv.

MATCHED-PERIOD DETRENDING VARIANT (this script vs. ersst_wwv_regression.py)
------------------------------------------------------------------------------
The original script's step 2 projects the SAME 'unfiltered' SST field used
to diagnose the pattern in step 1 -- seasonal cycle plus a linear+quadratic
trend removed, but that trend fit ONLY over a fixed 1930-2020 reference
period and then extrapolated across the whole record (see "WHAT 'REMOVE
SEASONAL CYCLE + LINEAR + QUADRATIC TREND' MEANS FOR SST" below). A 90-year
reference-period quadratic fit can underfit more recent, faster warming, so
some genuine secular trend can be left over in that 'unfiltered' field. If
the spatial shape of that leftover trend has any nonzero projection onto the
diagnosed pattern -- plausible, since the pattern includes both warm and
cold loadings, not because that alone guarantees overlap with an arbitrary
trend field, but because there's no mechanism forcing orthogonality between
them either -- PC(t) can inherit a trend component that has nothing to do
with genuine ENSO/recharge-discharge dynamics, and step 3's regression would
then credit the pattern with "explaining" trend variance that a completely
different, unrelated warming signal actually produced.

This script tests how much of the original script's result is attributable
to that specific mechanism by re-detrending the SST field between steps 1
and 2: after building the same 'unfiltered' field as before, EVERY grid
cell has its own independent linear+quadratic trend fit over its own FULL
period of record (not a fixed distant reference window, and not
extrapolated -- fit and evaluated over the same span) and removed --
detrend_linear_quadratic_2d() below, the field-wide analogue of
detrend_linear_quadratic() already used on the WWV side. Only the field fed
into step 2's projection changes:

  - Step 1 (regression_map(), diagnosing the pattern) still regresses
    against the ORIGINAL 'unfiltered' field, sst_anom_2d, exactly as in
    ersst_wwv_regression.py -- per the reasoning that step 1 is already
    trend-protected by construction (it's regressed against a DETRENDED WWV
    predictor), so there's no reason to change it here.
  - Step 2 (project_onto_pattern(), building PC(t)) now projects
    sst_anom_2d_projection, the further-detrended field, instead.
  - Steps 3-4 (regressing the real, undetrended WWV tendency onto PC(t) and
    reporting r^2) are unchanged in form -- they just now operate on a PC(t)
    built from the re-detrended field.
  - The year-block bootstrap null test is updated to match: each draw
    resamples the SAME reshuffled years from BOTH the original field (used
    to diagnose the null pattern, mirroring step 1) and the further-
    detrended field (used to project it, mirroring step 2) --
    _year_block_bootstrap_sst_multi() below -- rather than resampling one
    field and reusing it for both steps, so the null test's own
    diagnose/project pairing stays as physically consistent as the real
    analysis's.

If the upward trend in the SST-pattern reconstruction (visible in the
cumulative-reconstruction plots) survives largely intact here, that argues
for the trend being a genuine, physically real signal the pattern
captures (e.g. the ENSO/PDO rectification-asymmetry mechanism discussed
alongside this script) rather than a reference-period-detrending artifact;
if it shrinks substantially, that points the other way. Compare this
script's ersst_cumulative_*.png and ersst_pattern_variance_explained.csv
(written to OUTPUT_DIR below, a distinct directory from the original
script's, so both sets of results can be inspected side by side) against
ersst_wwv_regression.py's own outputs to see which.

MONTH-STRATIFIED PATTERN DIAGNOSIS (steps 1-2, done separately per calendar
month)
------------------------------------------------------------------------------
Steps 1 and 2 above, as just described, pool every calendar month together:
one pattern is diagnosed from ALL months of the detrended predictor at once,
and that single pattern is projected onto every month of the (further-
detrended) SST alike. But the SST configuration that favors WWV building up
or drawing down very plausibly varies by season (different prevailing
wind/current regimes, a seasonally migrating ITCZ/monsoon system, etc.), so
pooling all months into one regression can blend together -- or wash out --
up to 12 genuinely different spatial responses. CURRENTLY (see
RUN_BOOTSTRAP_TEST / RUN_DIVERGENCE_TEST below -- both temporarily OFF while
this is explored) steps 1-2 are instead run separately for each of the 12
calendar months, matching ersst_wwv_regression.py's own MONTH-STRATIFIED
PATTERN DIAGNOSIS section:

  1'. regression_map_by_month() calls regression_map() once per calendar
      month, each time restricting the detrended predictor to a CENTERED
      WINDOW of MONTH_WINDOW_RADIUS months on either side of that month
      (e.g. with the default MONTH_WINDOW_RADIUS=1, January pools
      December+January+February) before regressing -- against the ORIGINAL
      'unfiltered' field, sst_anom_2d, exactly as step 1 always has in this
      script (unchanged by this variant's own re-detrending, per the
      reasoning in the MATCHED-PERIOD DETRENDING VARIANT section above).
      This produces up to 12 separate slope maps per WWV region/threshold
      series, each fit on roughly (2*MONTH_WINDOW_RADIUS+1)*N_YEARS months
      of data rather than the pooled 12*N_YEARS a fully-pooled
      regression_map() call would see -- more samples than diagnosing from
      a single calendar month alone (MONTH_WINDOW_RADIUS=0) would give, at
      the cost of blurring together each month's pattern a bit with its
      immediate neighbors', but still a real loss of per-cell statistical
      power relative to full pooling, which is exactly why the Monte Carlo
      significance tests are off while this is explored; see their own
      CONFIG comments.

  2'. project_onto_monthly_patterns() projects each calendar month's SST --
      that single month only, NOT its window -- onto THAT month's own
      diagnosed pattern only -- against sst_anom_2d_projection, the
      FURTHER-DETRENDED field, exactly as step 2 always has in this script
      -- then reassembles the 12 interleaved results back into one
      continuous PC(t) series in the original time order. Everything
      downstream (steps 3-4, the cumulative reconstruction, the ENSO/PDO
      comparison) runs on that single reassembled PC(t) exactly as before,
      unchanged.

plot_region_regression_by_month() draws one figure per region x threshold
(rather than plot_region_regression()'s one region-wide figure), a 4x3 small
multiple of the 12 monthly patterns, so a season-dependent SST signature (or
its absence) is directly visible. plot_region_regression() itself is left in
place, unused for now, in case pooled-month diagnosis is wanted again later.

CUMULATIVE RECONSTRUCTION (a complementary check on the same r^2)
---------------------------------------------------------------------
r^2 alone doesn't show WHERE in time a pattern's predictive skill comes
from -- a pattern that only tracks the slow secular trend could still post
a nontrivial r^2 even if it says nothing about interannual variability.
build_implied_cumulative() (called from main() right after step 4) takes
the running cumulative sum of the real, undetrended tendency ("actual")
and of the tendency IMPLIED by the fitted PC relationship, slope*PC(t)
("implied"), both zeroed at t=0 (their first common month). The fitted
intercept is intentionally NOT included in the integration: since PC(t)
is z-scored (mean ~0), `intercept` from regress_timeseries() is always
~= mean(original_tendency) regardless of the predictor's real explanatory
power, so cumulatively summing it produces a straight-line trend matching
the real tendency's own long-term mean even for a predictor with
essentially zero genuine skill (see build_implied_cumulative()'s
docstring). Using the slope term alone means any resemblance between the
two curves' shapes -- including a shared long-term trend -- has to come
from the predictor's own structure rather than being guaranteed by
construction. Plotted by plot_region_cumulative() (one figure per region,
one panel per threshold, actual solid / implied dashed) and the
underlying series written to ersst_cumulative_reconstruction.csv.

TROPICAL-RESTRICTED PROJECTION (does tropical SST alone predict WWV?)
--------------------------------------------------------------------------
Everything above uses the full global SST field in step 2's projection.
main() also runs a second, parallel pass per WWV series that restricts
ONLY that projection step to grid cells within TROPICAL_LAT_MIN to
TROPICAL_LAT_MAX (23S-23N by default) -- project_onto_pattern()'s
restrict_mask argument zeroes out every extratropical grid cell in both
the numerator and denominator of the projection, so the resulting PC(t)
reflects tropical SST only. Nothing else changes: the pattern itself
(step 1) is still diagnosed once from the full global field, and every
WWV-side calculation (the detrended predictor, the real undetrended
tendency used in steps 3-4) is identical between the two passes -- only
the SST data feeding the projection differs. This tests whether the
build-up/draw-down signal in each assessed latitude band's WWV (60S-60N,
30N-60N, 20S-20N) is predictable from tropical SST alone, versus needing
extratropical SST to also be involved. Both passes' r^2/p-value land side
by side in ersst_pattern_variance_explained.csv (a "domain" column of
"global" vs. "tropical"), both cumulative reconstructions land in
ersst_cumulative_reconstruction.csv (columns suffixed "_tropical" for the
second pass), and plot_region_cumulative() is called once per pass,
producing ersst_cumulative_<region>.png (global) and
ersst_cumulative_tropical_<region>.png (tropical-only) per region.

BOOTSTRAP SIGNIFICANCE TEST (is the reconstruction better than chance?)
------------------------------------------------------------------------
r^2 and the cumulative-reconstruction plots show HOW MUCH of the real WWV
tendency's variance a diagnosed SST pattern explains, but not by itself
whether that's more than an unrelated SST field could produce just from
the pattern-diagnosis procedure's own flexibility -- step 1 regresses
~10-20 thousand grid cells against the WWV predictor, so even pure noise
SST will show SOME spurious spatial structure and, worse, projecting that
SAME noise field back onto its own overfit pattern (step 2) will trivially
correlate with whatever step 1 fit it to. A fair null test has to include
that same circularity, not just compare against a pattern-free baseline.

run_bootstrap_significance() does this with a year-block bootstrap:
  1. Split the SST record into complete calendar-year blocks (a leftover
     partial year at either end, if any, is left untouched -- it can't be
     swapped for a whole year).
  2. Resample those year-blocks WITH replacement (a standard annual block
     bootstrap; see _year_block_bootstrap_sst_multi()) and reassemble them,
     month-of-year aligned, into surrogate SST fields the same shape as the
     real ones. In THIS script, the SAME resampled year sequence is applied
     to BOTH the original 'unfiltered' field and the further-detrended
     projection field at once (see the MATCHED-PERIOD DETRENDING VARIANT
     section above), so the two stay a physically consistent pair for every
     draw, just as they are in the real (non-bootstrapped) analysis. This
     keeps each grid cell's own within-year persistence and the field's
     spatial coherence intact, while scrambling which year's SST actually
     lines up with which year of the real WWV record -- exactly what "no
     genuine temporal relationship between SST and WWV" should look like,
     without pretending SST has no autocorrelation of its own.
  3. Run the IDENTICAL steps 1-4 on that pair of surrogate fields against
     the REAL WWV tendency -- diagnose a (necessarily spurious) pattern
     from the surrogate 'unfiltered' field (step 1), project the surrogate
     further-detrended field onto that pattern (step 2), and regress the
     real tendency onto the resulting PC. This reproduces the real
     pipeline's self-referential structure (the same underlying year
     shuffle drives both the field used to diagnose AND the field used to
     project) so any inflation that structure causes shows up in the null
     too, not just in the real result.
  4. Repeat N_BOOTSTRAP times (1000 by default) to build a null
     distribution of r^2 and of the implied-cumulative curve.

Reported two ways: an empirical, one-sided p-value (the fraction of null
r^2 values at or above the real r^2, add-one smoothed) is the primary
significance statement -- see summarize_bootstrap() and
ersst_bootstrap_significance.csv. Both domains (global and tropical-
restricted projection) get their own null distribution, sharing the same
N_BOOTSTRAP surrogate SST draws for efficiency and so the two domains'
tests are directly comparable draw for draw. Toggle with RUN_BOOTSTRAP_TEST
/ N_BOOTSTRAP above. (This test's own result is no longer what's drawn on
the cumulative-reconstruction plots -- see CURVE-SIMILARITY SIGNIFICANCE
TEST below for what replaced it there.)

CURVE-SIMILARITY SIGNIFICANCE TEST (could an UNRELATED index have produced
this good a match between the actual and SST-pattern-implied curves?)
------------------------------------------------------------------------------
The natural null hypothesis for "is the SST-pattern-implied WWV curve
statistically similar to the actual curve" is not "are these two particular
residuals ordered unusually" (an earlier version of this test asked that,
by block-permuting the fitted residuals -- see CHANGE NOTE below for why
that wasn't quite the right question) but simply: IS THERE ANY REAL
RELATIONSHIP AT ALL between the diagnosed SST pattern and actual WWV
behavior, or could an index with no real connection to WWV -- but with the
same basic spectral/autocorrelation character (the same "redness") as the
real detrended WWV tendency -- have been pattern-matched against this same
SST field, projected through this variant's own further-detrended
projection field, and refit against the real WWV tendency just as
successfully, purely from the SST field's own high dimensionality?

This is a phase-randomization / Fourier-transform (FT) surrogate test,
following the method used in Roundy (2026, MDPI Forecasting 14(9):186) for
an analogous null-hypothesis composite test against a randomized MJO index
-- identical in construction to the one in ersst_wwv_regression.py (see
that module's own docstring for the full derivation); only the two-field
mechanics differ here. bootstrap_phase_randomization_divergence() shares
its implementation with that script (this variant just supplies
`sst_diagnosis_2d` = the unfiltered field and `sst_projection_2d` = the
further-detrended field, matching step 1 vs. step 2 above):

  1. Take the real regression residuals and their real cumulative sum,
     D_actual(t), zeroed at t=0.
  2. Build DIVERGENCE_N_BOOTSTRAP independent phase-randomized surrogates of
     the real detrended, standardized WWV predictor (_phase_randomize_1d()):
     randomize every frequency's phase (Uniform(0, 2*pi)) while leaving its
     amplitude untouched (the DC term, and the Nyquist term for an
     even-length series, are left exactly alone) -- the standard "FT
     surrogate" construction (Theiler et al. 1992), matching Roundy (2026)'s
     own methods section.
  3. For each surrogate, regress the REAL, unfiltered SST field
     (regression_map) against the surrogate to get a (typically weak,
     spurious) pattern -- full re-diagnosis, not a reuse of the real
     pattern -- then project the REAL further-detrended SST field onto that
     spurious pattern (this variant's own step 2) to get a null PC_null(t).
  4. Regress this draw's OWN synthetic "reality" -- NOT the fixed real WWV
     tendency -- onto PC_null(t): rescale the surrogate back to the real
     detrended predictor's physical units and mean, then add back
     `trend_only` (the real undetrended tendency minus the real detrended
     tendency, i.e. exactly the smooth trend detrending removed). See the
     DESIGN NOTE in ersst_wwv_regression.py's docstring for why this, and
     not the fixed real tendency, is the correct validation target:
     validating against the fixed real tendency was tried first and proved
     badly anti-conservative in calibration testing, because the real
     detrended predictor and the real undetrended tendency are nearly the
     same series, so a pattern diagnosed from a surrogate could partially
     reconstruct that very surrogate through the fixed target regardless of
     true SST content ("self-referential overfitting"). Cumulatively sum
     this null fit's own residuals to get a null divergence trajectory
     D_null(t) -- what's plotted as the band, added onto the real implied
     curve so it stays comparable in absolute WWV units -- and separately
     compute the TEST STATISTIC on DEMEANED residuals (both real and null),
     for the same reason established when this test used block-permutation:
     a residual sequence running mostly one sign for a long stretch has a
     raw cumulative sum that's nearly monotonic regardless of ordering,
     which would make a raw-cumsum statistic nearly blind to clustering.
  5. Repeat DIVERGENCE_N_BOOTSTRAP times (1000 by default, matching Roundy
     2026's own "repeated 1000 times"); the empirical, one-sided p-value is
     the fraction of null max|demeaned D_null| values at or below the real
     max|demeaned D_actual| (add-one smoothed). SMALL means the real fit
     reconstructs the actual WWV curve more closely than a spuriously-
     diagnosed, unrelated-but-similarly-structured index typically manages
     by chance (the null of "no real relationship" is rejected); LARGE means
     an unrelated index of the same spectral character could, often enough,
     fit about this well anyway.

This is the test drawn on plot_region_cumulative()'s cumulative-
reconstruction figures: the shaded band is the null D(t) distribution's
2.5th/97.5th percentile envelope added onto the implied curve, and the
annotated "no-relationship p" is the max|demeaned D| test above. Both
domains (global and tropical-restricted) share the same DIVERGENCE_N_
BOOTSTRAP surrogate draws (one regression_map() call per draw serves both
projections). UNLIKE the test's earlier block-permutation version, this one
needs a full SST-wide regression_map() call per surrogate draw, so its cost
is comparable to the RUN_BOOTSTRAP_TEST SST-year bootstrap above, NOT
"milliseconds" -- budget accordingly. Toggle with RUN_DIVERGENCE_TEST /
DIVERGENCE_N_BOOTSTRAP.

CHANGE NOTE (block-permutation -> phase-randomization): an earlier version
of this test built its null by randomly permuting length-36-month blocks of
the real fitted residuals, asking "is the specific time-order of these
residuals unusual, given their magnitudes" -- a narrower, different
question than "is there a real relationship at all," since it assumes the
regression fit is basically right on average and can't detect a pattern
whose apparent skill is entirely chance/overfitting. The phase-
randomization test above, matching ersst_wwv_regression.py, replaces it for
exactly that reason (and went through the same validation-target
correction documented in that script's own CHANGE NOTE before being
adopted here).

LEAVE-ONE-YEAR-OUT CROSS-VALIDATED SKILL CHECK (is the reconstructed skill
genuinely out-of-sample, without a Monte Carlo null at all?)
------------------------------------------------------------------------------
RUN_BOOTSTRAP_TEST and RUN_DIVERGENCE_TEST above are both off (2026-09-19)
because their own null-generating machinery still assumes ONE pooled-month
pattern per region/threshold, not the up-to-12 monthly patterns the MONTH-
STRATIFIED PATTERN DIAGNOSIS section above now diagnoses. Reworking either
to be month-aware would multiply an already-expensive Monte Carlo (hundreds
to a thousand full re-diagnoses) by up to 12x more regression_map() calls
per draw. This section is a DIFFERENT, much cheaper way to address the same
underlying worry -- that step 1's diagnosis searches ~10-20 thousand grid
cells for whichever pattern best matches the training predictor, so even
step 2's projection of an unrelated SST field back onto that pattern can
look skillful purely from the search's own flexibility (the "circularity"
problem both Monte Carlo tests exist to rule out) -- without a Monte Carlo
null at all: instead of asking "could an unrelated surrogate produce this
by chance," this asks "does the pattern actually generalize to data it
never saw."

project_onto_monthly_patterns_loyo() implements leave-one-YEAR-out (LOYO)
cross-validation of steps 1'-2' together:

  1. For every calendar year Y present in the SST record, call
     regression_map_by_month() with exclude_years={Y} (or a wider window if
     LOYO_BUFFER_YEARS > 0) -- diagnosing all 12 monthly windowed patterns
     from every OTHER year's data only. Year Y's own data never touches the
     pattern used to evaluate year Y.

  2. Project ONLY year Y's own SST rows (still one calendar month onto its
     own pattern, never a neighbor's, exactly as project_onto_monthly_
     patterns() always has) onto that Y-excluded pattern set, for both the
     global and tropical-restricted domains (sharing the same per-fold
     diagnosis, since it's the expensive part and projection is cheap).

  3. Repeat for every year and splice the results back into one continuous
     PC(t) series spanning the whole record -- every single timestep in it
     is a genuinely out-of-sample projection.

  4. Feed that PC(t) into the SAME steps 3-4 as the in-sample pathway
     (regress_timeseries_with_autocorr_pvalue(), build_implied_cumulative())
     to get an out-of-sample r^2/p-value and cumulative reconstruction,
     landing in ersst_pattern_variance_explained.csv and
     ersst_cumulative_reconstruction.csv alongside the in-sample results
     (a "method" column distinguishes "in_sample" from "loyo_cv"), and
     plotted via the same plot_region_cumulative() the in-sample pathway
     uses (filename_suffix="_loyocv" / "_loyocv_tropical").

WHY LEAVE-ONE-***YEAR***-OUT, NOT A 50/50 OR K-FOLD SPLIT: a design that
holds out large contiguous blocks (e.g. half the record) would use two
substantially different training sets on either side of the split, so the
diagnosed pattern could differ enough between them that the reassembled
PC(t) visibly jumps at the fold boundary -- a real problem for a series
that then gets cumulatively summed (build_implied_cumulative()), where a
single discontinuity propagates into every later timestep. Leaving out only
ONE year at a time keeps each fold's training set almost identical to every
other fold's (removing 1 year out of many decades barely moves a pooled
regression), so adjacent years' out-of-fold patterns -- and the reassembled
PC(t) -- should stay close to continuous in practice, provided the true
pattern really is reasonably stable across the record (if it drifts
substantially decade to decade, LOYO would reveal that as visible drift in
the reconstructed patterns/skill, which would itself be a finding).

CAVEAT -- this is NOT a substitute for the Monte Carlo tests in every
respect, only for the circularity problem: excluding a single calendar
year does not fully separate that year from its immediate neighbors if a
real event (e.g. an ENSO episode) straddles a Dec/Jan boundary, since the
neighboring year (still in the training set) then carries a trace of the
very same event. LOYO_BUFFER_YEARS widens the exclusion window around each
held-out year (at the cost of a smaller training pool and slightly more
fold-to-fold pattern drift) if that turns out to matter -- compare LOYO_CV
skill at LOYO_BUFFER_YEARS=0 against a run with it set to 1 or 2; if skill
barely changes, cross-year leakage isn't a material concern here. Also,
regress_timeseries_with_autocorr_pvalue()'s autocorrelation-adjusted
p-value is an approximate, analytic fix (effective-sample-size correction
from each series' own lag-1 autocorrelation, Bretherton et al. 1999-style)
for the ordinary autocorrelation problem any OLS significance test faces --
it is a reasonable stand-in while the Monte Carlo machinery above is
reworked for month-stratified diagnosis, not as rigorous as a full
block-bootstrap or phase-randomization null. RUN_BOOTSTRAP_TEST and
RUN_DIVERGENCE_TEST remain in the code, fully functional as direct-called
functions, for whenever that rework happens.

LEAVE-ONE-YEAR-OUT PATTERN UNCERTAINTY BAND (how much would the cumulative
reconstruction shift if the diagnosed pattern had come out a bit differently?)
------------------------------------------------------------------------------
LOYO cross-validation above already produces up to N (one per calendar year)
independent out-of-fold diagnoses of each calendar month's pattern -- a
byproduct that can be turned into an error bar on the final cumulative
reconstruction, not just a single out-of-sample skill number. LOYO_BAND_Z
(None disables this; 1.96 by default) controls it:

  1. While looping over held-out years, project_onto_monthly_patterns_loyo()
     now also stashes every fold's own out-of-fold pattern (one map per
     calendar month, per held-out year).

  2. After all folds are done, it computes, separately for each calendar
     month and each grid cell, the plain standard deviation of that
     pattern's value ACROSS all folds that diagnosed it (ddof=1, i.e. the
     usual sample standard deviation of the ~N-1 to N fold-specific
     estimates available for that month) -- pattern_std_by_month. This is
     NOT a formal delete-1 jackknife standard error (which would additionally
     rescale by sqrt(N-1) to estimate the sampling uncertainty of the
     FULL-sample estimate); it's the plainer, more literal reading of "the
     standard deviation of the cross-validated patterns," and it answers a
     slightly different, still useful question: how much did the diagnosed
     pattern actually vary from fold to fold?

  3. For each held-out year Y, its own out-of-fold pattern is shifted by
     +/- LOYO_BAND_Z * pattern_std_by_month (per grid cell, per month) to
     make a "high" and "low" companion pattern, and year Y's own SST rows
     are reprojected onto each of those exactly as step 2 of the main LOYO
     loop projects onto the unperturbed pattern. Splicing every year's
     high/low projections back together the same way as the central PC(t)
     gives two more full-record series, pc_global_high/pc_global_low (and
     the _tropical equivalents).

  4. main() runs both companion series through build_implied_cumulative()
     using the SAME fitted slope (fit_loyo / fit_loyo_tropical) as
     the central LOYO reconstruction -- deliberately NOT refitting steps 3-4
     for the high/low series -- so every difference between the high/low
     curves and the central curve traces back to pattern amplitude alone,
     not to a different PC-to-tendency conversion. Because a "high" pattern
     shift doesn't necessarily mean a higher cumulative value at every
     timestep (the sign of the projection depends on the sign of the SST
     anomaly being projected), the two companion cumulative series are
     sorted pointwise into lower/upper envelopes via a plain min/max rather
     than assumed to keep a fixed high/low identity throughout the record.

  5. The resulting (lower, upper) envelope is shaded on the LOYO cumulative
     reconstruction plots via plot_region_cumulative()'s band_by_threshold
     argument, labeled "Pattern-uncertainty range (leave-one-year-out)," and
     the four extra companion series (both domains x high/low) are written
     out alongside the other cumulative series in
     ersst_cumulative_reconstruction.csv for anyone who wants to inspect the
     bounds numerically.

WHAT THIS IS NOT: this band is not a significance test and answers a
different question than RUN_BOOTSTRAP_TEST/RUN_DIVERGENCE_TEST or the LOYO
out-of-sample r^2/p-value above -- it says nothing about whether the
relationship could be pure chance. It's a sensitivity/precision band: even
granting that the pattern is real and the regression is meaningful, how much
does the specific numeric shape of the diagnosed pattern vary depending on
which years happen to be in the training set, and how much does that
variation move the final cumulative reconstruction? A wide band means the
diagnosed pattern itself is still fold-sensitive (more data, or a coarser
month window, might help); a narrow band means the pattern is stable across
folds regardless of what the significance tests separately say about it.

COST: storing every fold's full pattern array (up to 12 months x N held-out
years x however many grid cells) is the only real added expense -- for a
~10-20 thousand-cell global grid and ~60-70 years of monthly SST this is a
few hundred MB at most, released once project_onto_monthly_patterns_loyo()
returns. Set LOYO_BAND_Z = None to skip building the band (and its second
reprojection pass) while still getting the central LOYO skill check.

ENSO/PDO COMPARISON (is the projected PC "ENSO," or the ocean's memory of it?)
--------------------------------------------------------------------------------
A diagnosed pattern that looks like a La Nina/El Nino SST teleconnection
(cold equatorial tongue + warm subtropical/midlatitude Pacific horseshoe,
or the reverse) raises an obvious question: does projecting SST onto it
just reproduce a standard ENSO index? Usually not exactly, and the
difference is diagnostically useful. The pattern is diagnosed from the
*whole* global SST field, not just the tropical Nino3.4 box, so it's free
to lean on whatever extratropical loading (typically North Pacific,
PDO-shaped) helps it track the WWV tendency -- and PDO-like North Pacific
SST is understood to be substantially the ocean's own multi-year,
integrated memory of a sequence of ENSO events (via atmospheric
teleconnection and oceanic Rossby-wave adjustment), not merely a
same-month copy of the tropical anomaly. If the pattern's projection PC(t)
tracks a PDO index more closely (and at a longer characteristic lag) than
it tracks instantaneous ONI, that says the recharge/discharge signal this
script is finding is closer to "the ocean's persistent response to ENSO
forcing" than to "ENSO itself" -- which also bears on the trend/rectification
question above: a persistent, asymmetric-by-construction oceanic memory
of unequal El Nino/La Nina events is a much more physically direct
candidate for explaining decadal WWV behavior than instantaneous ENSO is.

compare_pc_to_climate_indices() correlates a PC(t) series against one or
more reference indices (ONI, PDO by default -- both standard NOAA PSL
ascii files, loaded by load_climate_index()) at a range of monthly lags
(INDEX_COMPARISON_MAX_LAG_MONTHS in each direction); positive lag means
the REFERENCE INDEX leads PC(t) by that many months, i.e. "does the index
`lag` months ago predict today's PC" -- the physically relevant direction
for testing an integrated/delayed oceanic response. plot_index_comparison()
draws the resulting lag-correlation curves (one line per index) for every
threshold in a region, annotating each with its strongest-|r| lag; results
for every region x threshold x domain (global and tropical-restricted PC)
land in ersst_pc_vs_climate_indices.csv. Toggle with RUN_INDEX_COMPARISON.

WHAT "REMOVE SEASONAL CYCLE + LINEAR + QUADRATIC TREND" MEANS FOR SST
------------------------------------------------------------------------
For every grid cell independently, SST(t) is fit by ordinary least squares
against a design matrix of:
  - 12 monthly-climatology indicator columns (this *is* the seasonal cycle
    -- no smoothing/harmonics assumed, unlike the Fourier fit used for WWV)
  - a linear-in-time term (years since the full record's first month, see
    build_design_matrix())
  - a quadratic-in-time term
fit using ONLY the 1930-01-01 to 2020-12-31 reference period, then
evaluated across the *entire* record and subtracted -- so a 2021-2026
warm/cool spell is judged an anomaly relative to the 1930-2020 climatology
and trend, not against its own withheld data. This mirrors "based on the
period 1930-2020" in the request as literally as possible. This SST
anomaly field is what's meant by "unfiltered" in step 1 above (and in the
original ersst_wwv_regression.py's step 2 as well): in THAT script it is
NOT detrended a second time for the analysis, only the WWV predictor is
(step 1). In THIS script, step 2 instead projects a further-detrended
version of this same field -- see detrend_linear_quadratic_2d() and the
MATCHED-PERIOD DETRENDING VARIANT section above.

REGRESSION MAPS
----------------
Both the step-1 predictor (the detrended WWV tendency) and, by
construction, the step-2 PC time series come out in units of "standard
deviations of the detrended WWV tendency," so every map is in the standard
climate-science convention of "SST anomaly (degC) per one standard
deviation of the predictor" -- directly comparable in magnitude across all
region x threshold WWV series, the same convention used for e.g.
Nino3.4-regressed SST maps.

DEFAULT SCOPE: every WWV series found in WWV_DIFF_CSV is regressed (one
column per region x threshold combination -- currently 3 regions x 4
thresholds, 10/15/20/30 degC, from THRESHOLDS_C in
oras5_warm_water_volume.py), one figure per region with one subplot row
per threshold, since the compute cost is trivial and it's not obvious in
advance which region/threshold combination will show the cleanest tropical
pattern -- inspect all of them and keep whichever the paper needs. Nothing
here needs editing if THRESHOLDS_C changes again -- thresholds are
discovered from the CSV's column names, and the figure layout sizes itself
to however many are found.

SETUP
-----
Needs the same environment as oras5_warm_water_volume.py (xarray + a
NetCDF backend: netCDF4 or h5netcdf), plus scipy (for the significance
test) and, optionally, cartopy (for coastlines/map projection -- if it
isn't installed the script still runs and produces the same maps, just
without a proper map projection or coastlines; ERSST's land cells are NaN
so continents still show up as blank gaps in the pcolormesh either way):

    pip install xarray netCDF4 scipy matplotlib pandas numpy
    pip install cartopy   # optional, recommended

USAGE
-----
Run this *after* both oras5_warm_water_volume.py and
plot_warm_water_volume.py have produced both
/roundylab_rit/roundy/warmvolume/wwv_anomaly.csv (see WWV_ANOMALY_CSV
below) and .../wwv_anomaly_centered_diff.csv (see WWV_DIFF_CSV below):

    python ersst_wwv_regression.py

The ERSST file (~155 MB) is downloaded once to ERSST_LOCAL_PATH and reused
on subsequent runs.
"""

from __future__ import annotations

import hashlib
import pickle
import re
import sys
import time
import urllib.error
import urllib.request
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import ndimage, stats

# --------------------------------------------------------------------------
# CONFIGURATION -- edit these
# --------------------------------------------------------------------------

# Canonical NOAA PSL direct-download URL for ERSSTv5 monthly mean SST --
# only used as a fallback if ERSST_LOCAL_PATH doesn't already exist.
# (Mirrored at https://psl.noaa.gov/thredds/fileServer/Datasets/noaa.ersst.v5/sst.mnmean.nc
# if this one is ever unreachable.)
ERSST_URL = "https://downloads.psl.noaa.gov/Datasets/noaa.ersst.v5/sst.mnmean.nc"

# You already have an ERSST copy locally -- point this at it (adjust the
# filename below if it's not called sst.mnmean.nc) and nothing will be
# downloaded; _ensure_ersst_download() only fetches ERSST_URL when this
# path doesn't exist yet.
ERSST_LOCAL_PATH = Path("/roundylab_rit/roundy/era5/sst.mnmean.nc")
FORCE_REDOWNLOAD = False

WWV_DIFF_CSV = Path("/roundylab_rit/roundy/warmvolume/wwv_anomaly_centered_diff.csv")
# Plain WWV anomaly (seasonal cycle removed, NOT detrended) -- this script
# detrends it itself (step 1 of the methodology above) rather than reusing
# the already-undetrended tendency in WWV_DIFF_CSV for that step.
WWV_ANOMALY_CSV = Path("/roundylab_rit/roundy/warmvolume/wwv_anomaly.csv")
# Distinct from ersst_wwv_regression.py's own .../ersstfigs so this variant's
# figures/CSVs never collide with, or overwrite, the original script's --
# letting both be inspected and compared side by side (see the MATCHED-
# PERIOD DETRENDING VARIANT section in the module docstring above).
OUTPUT_DIR = Path("/pr11/roundy/public_html/erssttrendfigs")

REFERENCE_START = "1930-01-01"
REFERENCE_END = "2020-12-31"

ALPHA = 0.05  # significance level for hatching non-significant regions

# Second, parallel PC/cumulative-reconstruction pass restricted to only
# tropical SST when projecting (step 2) -- everything else (the pattern
# diagnosis in step 1, and every WWV-side calculation) is unchanged; see
# project_onto_pattern()'s restrict_mask and main()'s tropical_mask_flat.
TROPICAL_LAT_MIN = -23.0
TROPICAL_LAT_MAX = 23.0

# Month-stratified pattern diagnosis (see the module docstring's MONTH-
# STRATIFIED PATTERN DIAGNOSIS section and regression_map_by_month()):
# each calendar month's pattern is diagnosed from a centered window of
# 2*MONTH_WINDOW_RADIUS+1 calendar months rather than that single month
# alone, e.g. MONTH_WINDOW_RADIUS=1 pools Dec+Jan+Feb to diagnose the
# January pattern -- roughly (2*MONTH_WINDOW_RADIUS+1)x as many years of
# data per regression, at the cost of blurring together adjacent months'
# structure a bit. MONTH_WINDOW_RADIUS=0 recovers the original single-
# calendar-month-only behavior. Wraps around the Dec/Jan boundary.
MONTH_WINDOW_RADIUS = 1

# Layout(s) for the by-calendar-month pattern-map figures
# (plot_region_regression_by_month(), which the modulation, amplitude-
# constrained and smoothed-monthly scripts also call for their early/late
# maps). Any of:
#   "seasons" -- PUBLICATION layout: a large 2x2 figure of just the four
#                seasonal-cycle months in PUBLICATION_MONTHS (default
#                Jan/Apr/Jul/Oct). With MONTH_WINDOW_RADIUS=1 each of these
#                months already pools a 3-month window, so they ARE
#                DJF/MAM/JJA/SON -- no refitting; the panels are titled that
#                way. With any other radius they are titled "centered on
#                Jan" etc. Written to ..._by_season_... (abbreviated
#                "by_seas") files.
#   "months"  -- the full 12-month diagnostic grid (4 columns x 3 rows),
#                written to the original ..._by_month_... files.
# The first entry's figure is the one whose path the function returns.
# Use ("months",) to recover the previous behavior exactly.
MAP_LAYOUTS = ("seasons", "months")
PUBLICATION_MONTHS = (1, 4, 7, 10)

# Year-block bootstrap significance test (see run_bootstrap_significance()
# and the module docstring's BOOTSTRAP SIGNIFICANCE TEST section). Set
# RUN_BOOTSTRAP_TEST = False to skip it entirely and get just the regression
# maps and cumulative-reconstruction figures (fast). N_BOOTSTRAP=1000 is
# thorough but slow -- expect very roughly 30-70 minutes total across all
# region x threshold series on a full-resolution ERSST grid (the dominant
# cost is one gridded OLS regression per bootstrap draw per series); drop it
# to a few hundred for a quicker look while iterating.
# TEMPORARILY OFF (2026-09-19, at the user's request) while exploring
# month-stratified pattern diagnosis (see the module docstring's MONTH-
# STRATIFIED PATTERN DIAGNOSIS section): this test's own machinery
# (run_bootstrap_significance()) still assumes ONE pooled-month pattern per
# region/threshold, so it hasn't been updated to reflect the new 12-patterns-
# per-series reconstruction yet -- re-enable only after that's done, or its
# result won't correspond to what the regression maps/cumulative plots now
# actually show.
RUN_BOOTSTRAP_TEST = False
N_BOOTSTRAP = 1000
BOOTSTRAP_SEED = 42
BOOTSTRAP_PROGRESS_UPDATES = 20  # ~20 status lines over the run, regardless of N_BOOTSTRAP

# Once computed, a region's bootstrap results (the null r^2 and implied-
# cumulative arrays for every threshold) are pickled here, keyed by a hash
# of exactly the inputs that would change them (the WWV predictor/tendency
# data, N_BOOTSTRAP, and BOOTSTRAP_SEED) -- see _bootstrap_cache_key(). On
# the next run, if that hash still matches, the cached results are loaded
# instead of re-running the 30-70 minute Monte Carlo, so tweaking plot
# colors/labels/layout doesn't require repeating it. Change the WWV data,
# N_BOOTSTRAP, or BOOTSTRAP_SEED and the cache is automatically detected as
# stale and recomputed (and overwritten). Set USE_BOOTSTRAP_CACHE = False
# to always recompute, or delete BOOTSTRAP_CACHE_DIR to clear it by hand.
# Deliberately NOT under OUTPUT_DIR: OUTPUT_DIR is served out of public_html
# (figures/CSVs meant to be browsable), while this cache is just pickled
# intermediate arrays -- keeping it on roundylab_rit instead avoids putting
# large, non-public bootstrap-cache files under the public web root. Its own
# "ersst_wwv_regression_detrended_projection" subfolder (rather than
# bsoutput's bare root) keeps this variant's cache files from colliding with
# the original script's -- _bootstrap_cache_path() names cache files only by
# region code, and _bootstrap_cache_key() doesn't encode which SST
# projection field was used, so the two scripts sharing one un-subdivided
# directory could load each other's stale results for a same-named region.
USE_BOOTSTRAP_CACHE = True
BOOTSTRAP_CACHE_DIR = Path("/roundylab_rit/roundy/bsoutput/ersst_wwv_regression_detrended_projection")

# Curve-similarity significance test (see bootstrap_phase_randomization_
# divergence() and the module docstring's CURVE-SIMILARITY SIGNIFICANCE TEST
# section) -- tests whether an index with NO real relationship to WWV, but
# the same power spectrum as the real detrended WWV predictor, could have
# been pattern-matched against this SST field (via a full re-diagnosis per
# draw) and reconstructed a WWV-tendency-like curve about this well by
# chance. This is the test shown (band + p-value) on the cumulative-
# reconstruction plots; RUN_BOOTSTRAP_TEST above still runs separately and
# still lands in its own CSV, since it answers a genuinely different
# question (real skill vs. chance) worth keeping.
# TEMPORARILY OFF (2026-09-19, at the user's request) for the same reason as
# RUN_BOOTSTRAP_TEST just above -- this test's own null-generation still
# assumes ONE pooled-month pattern per surrogate draw, not yet updated for
# month-stratified diagnosis. Re-enable only after that rework is done.
RUN_DIVERGENCE_TEST = False
DIVERGENCE_N_BOOTSTRAP = 1000  # matches Roundy (2026)'s "repeated 1000 times"
DIVERGENCE_SEED = 123

# LEAVE-ONE-YEAR-OUT CROSS-VALIDATED SKILL CHECK (see project_onto_monthly_
# patterns_loyo() and the module docstring's LEAVE-ONE-YEAR-OUT CROSS-
# VALIDATED SKILL CHECK section) -- while RUN_BOOTSTRAP_TEST and
# RUN_DIVERGENCE_TEST above are off pending a month-stratified rework,
# THIS is the active significance check (2026-09-20, at the user's
# request): for every calendar year, diagnose that year's 12 monthly
# patterns using every OTHER year's data, then project that year's own SST
# onto its own out-of-fold pattern -- so the reconstructed PC(t)/cumulative
# skill is genuinely out-of-sample everywhere, with no re-diagnosis-per-
# surrogate-draw Monte Carlo needed to rule out the pattern-search
# circularity a plain in-sample fit would have. Costs roughly N_YEARS
# regression_map_by_month() calls (one per held-out year) rather than
# N_BOOTSTRAP/DIVERGENCE_N_BOOTSTRAP of them -- a few dozen to ~100 instead
# of hundreds to a thousand, and cached the same way as the year-block
# bootstrap (see LOYO_CACHE_DIR) since it's still not free.
RUN_LOYO_CV_TEST = True
# 0 = exclude only the held-out calendar year itself from training (plain
# leave-one-year-out). >0 also excludes that many years immediately before
# and after it (e.g. 1 excludes year-1, year, year+1: 3 years removed per
# fold) for more independence from an ENSO event straddling a Dec/Jan
# boundary, at the cost of a smaller training pool and slightly more
# fold-to-fold pattern drift. Start at 0; only raise this if LOYO_CV skill
# looks suspiciously close to the in-sample fit.
LOYO_BUFFER_YEARS = 0
# z-multiplier for the pattern-uncertainty band (see project_onto_monthly_
# patterns_loyo()'s own PATTERN-UNCERTAINTY BAND section and the module
# docstring's LEAVE-ONE-YEAR-OUT PATTERN UNCERTAINTY BAND section): each
# held-out year's own out-of-fold pattern is shifted by +/- LOYO_BAND_Z
# times the cross-fold standard deviation of that calendar month's pattern
# (per grid cell), then reprojected, to get "high"/"low" companion PC(t)
# series -- 1.96 for an approximate 95% range under a normal
# approximation. Set to None to skip the band (saves the extra
# reprojection pass, not the per-fold diagnosis itself).
LOYO_BAND_Z = 1.96
USE_LOYO_CACHE = True
LOYO_CACHE_DIR = BOOTSTRAP_CACHE_DIR / "loyo_cv"

# SCALING OF THE IMPLIED (CUMULATIVE) PC PROJECTIONS (added 2026-10-19 at the
# user's request). The "adjustment" that converts PC(t) into km^3/month -- the
# slope `fit["slope"]` of the real WWV tendency regressed on PC(t) -- is, by
# default (None), the ordinary full-series OLS slope. A full-series slope is
# partly set by how much of the tendency's and PC's variance sits in the
# long-term trend itself, so the trend that then emerges from slope*PC can be
# inflated (or deflated) by the very trend it is supposed to be testing. With a
# (low, high) pair of periods in YEARS, e.g. (2, 10) or (2, 15), BOTH series are
# band-pass filtered (smooth Gaussian: low-pass at `low` years minus low-pass at
# `high` years, so periods shorter than `low` and longer than `high` are removed,
# the secular trend with them), the slope is estimated from the FILTERED pair
# only, and that slope is then applied to the UNFILTERED PC(t) -- so the full
# series, trend included, is still integrated, just with a scale factor that the
# trend did not help choose. Everything that reads fit["slope"] (build_implied_
# cumulative(), implied_trend_diagnostic(), the band-split diagnostic, every
# script that calls regress_timeseries_with_autocorr_pvalue()) follows this
# setting; the r, r^2 and p-values in the fit dict remain the full-series
# statistics, with the band-limited r reported separately as "r_band".
# The cached LOYO PC series are unaffected (only the scaling changes).
SLOPE_FIT_BAND_YEARS = (2.0, 10.0)
SLOPE_BAND_EDGE_MIN_WEIGHT = 0.75   # filtered values are NaN where the kernel is >25% off the record

# TREND-RETAINED PATTERN DIAGNOSIS variant (added 2026-09-25 at the user's
# request): every pathway above diagnoses step 1's SST pattern against
# `tendency_detrended` (the DETRENDED WWV tendency), so the pattern itself
# is barred from reflecting the ocean's real long-term trend. This toggle
# adds a PARALLEL pathway where step 1 is instead diagnosed against
# `original_tendency` (the REAL, undetrended WWV tendency) -- letting the
# pattern absorb whatever long-term-trend-correlated SST structure exists
# -- while step 2 still projects the SAME further-detrended
# `sst_anom_2d_projection` field onto it (i.e. only the step-1 PREDICTAND
# changes; the projection field, and steps 3-4's regression against the
# real tendency, are unchanged from the pathway above). Produces its own
# cumulative-reconstruction figure/CSV rows, in-sample and (if
# RUN_LOYO_CV_TEST is also on) leave-one-year-out cross-validated, so the
# two pattern-diagnosis choices can be compared side by side. Global
# domain, plus a tropical-only parallel pass if RUN_TREND_VARIANTS_TROPICAL
# (below) is on.
RUN_TREND_RETAINED_PATTERN_VARIANT = True

# SST-TREND-RETAINED PATTERN DIAGNOSIS variant (added 2026-09-25, directly
# following up on RUN_TREND_RETAINED_PATTERN_VARIANT above): that variant
# retains the WWV tendency's own trend but still diagnoses step 1's
# pattern against `sst_anom_2d` -- which, as it turns out, ALREADY had its
# own long-term trend fit away (seasonal cycle + linear + quadratic trend
# over REFERENCE_START..REFERENCE_END, removed across the whole record --
# see fit_seasonal_trend() just above main()'s preprocessing). So there
# was little trend-correlated SST structure left in that field for even a
# trend-retaining WWV predictor to find, which is why that variant's
# pattern maps looked nearly identical to the plain detrended-pattern
# pathway's own.
#
# This toggle fixes THAT half of the problem: step 1 here is diagnosed
# against `sst_anom_2d_sst_trend_retained` -- the SAME SST field with only
# its SEASONAL CYCLE removed (fit_seasonal_trend(..., include_trend=
# False)), so the field's own real secular trend is left in place -- paired
# with the REAL, undetrended WWV tendency (same predictand as the
# variant above). Step 2's projection still uses the SAME further-
# detrended `sst_anom_2d_projection` as every other pathway in this
# script, per the user's own request: only step 1's SST field changes
# here, never step 2's, so the cumulative reconstruction is never
# guaranteed a trend match by construction the way a step-2 projection
# of an undetrended field would be. Produces its own cumulative-
# reconstruction figure/CSV rows and its own SST pattern-map figure, both
# in-sample and (if RUN_LOYO_CV_TEST is also on) leave-one-year-out
# cross-validated. Global domain, plus a tropical-only parallel pass if
# RUN_TREND_VARIANTS_TROPICAL (below) is on.
RUN_SST_TREND_RETAINED_PATTERN_VARIANT = True

# TROPICAL-ONLY versions of the two trend-retained static-monthly-pattern
# variants above (added 2026-10-26 at the user's request). The plain
# detrended-pattern pathway has always had a parallel tropical-only pass;
# the WWV-trend-retained and SST-trend-retained variants were global-only.
# With this on, each variant gets the SAME step-1 monthly patterns it
# already diagnoses (unchanged), but step 2's projection sums only over
# SST grid cells within TROPICAL_LAT_MIN..TROPICAL_LAT_MAX -- exactly how
# the plain pathway's tropical pass works. Adds, per variant, in-sample
# and (if RUN_LOYO_CV_TEST is on) leave-one-year-out tropical PC(t)
# columns ("*_PC_trend_pattern_tropical", "*_PC_sst_trend_pattern_tropical",
# plus the *_loyocv_tropical cumulative columns), summary-CSV rows with
# domain "tropical_trend_pattern" / "tropical_sst_trend_pattern", and
# cumulative figures with suffixes "_trend_pattern_tropical",
# "_trend_pattern_loyocv_tropical", "_sst_trend_pattern_tropical",
# "_sst_trend_pattern_loyocv_tropical". NOTE on the LOYO caches: they are
# keyed without regard to the tropical mask, so a cache written by an
# older version of this script (global only) has no tropical PC; those
# are detected and recomputed once, then re-cached with the tropical PC.
RUN_TREND_VARIANTS_TROPICAL = True

# ENSO/PDO comparison diagnostic (see compare_pc_to_climate_indices() and
# the module docstring's ENSO/PDO COMPARISON section): is the diagnosed
# pattern's projection more like instantaneous tropical ENSO, or more like
# the North Pacific's longer-memory response to it (PDO)? Both are the
# standard NOAA PSL "year + 12 monthly values" ascii index files -- swap
# ONI for Nino3.4 (https://psl.noaa.gov/data/correlation/nina34.data) if
# you'd rather compare against that instead. Only fetched if the local
# path doesn't already exist, same as ERSST above.
ONI_URL = "https://psl.noaa.gov/data/correlation/oni.data"
ONI_LOCAL_PATH = Path("./climate_indices/oni.data")
PDO_URL = "https://psl.noaa.gov/pdo/data/pdo.timeseries.ersstv5.data"
PDO_LOCAL_PATH = Path("./climate_indices/pdo.data")
FORCE_REDOWNLOAD_INDICES = False
# These ascii index files use a large-magnitude sentinel (-99.9, -999.9,
# etc.) for missing months; real ONI/PDO values never approach this in
# magnitude, so anything at or beyond it is treated as missing.
INDEX_MISSING_VALUE_ABS_THRESHOLD = 90.0
# How many months of lead/lag to scan in each direction. PDO's response to
# ENSO forcing (via atmospheric teleconnection + oceanic Rossby-wave
# adjustment) typically shows up over several months to ~2 years, so this
# comfortably covers that.
INDEX_COMPARISON_MAX_LAG_MONTHS = 24
RUN_INDEX_COMPARISON = True

# OUTPUT SIMPLIFICATION (added 2026-09-28 at the user's request): with
# three pattern-diagnosis pathways now running side by side (plain
# detrended-tendency, WWV-trend-retained, SST-trend-retained), the full
# figure set had gotten redundant -- the plain/detrended-tendency
# pathway's results looked nearly identical to the trend-retained one
# (see the pc_corr_vs_detrended_pattern diagnostic and the discussion
# around it), and the in-sample (non-cross-validated) cumulative figures
# add little beyond what the LOYO ones already show more rigorously. These
# three toggles trim the FIGURE OUTPUT only -- they do NOT skip the
# underlying regression/fit computation for the plain/detrended-tendency
# pathway, because compare_pc_to_climate_indices() (the ENSO/PDO
# comparison) and the ersst_pc_series.csv export that sst_solar_combined_
# wwv_regression.py reads (its "_PC_global"/"_PC_tropical" columns) both
# still depend on that pathway's pc_series/pc_tropical_series existing.
# Turning off RUN_DETRENDED_TENDENCY_PATTERN_FIGURES only suppresses that
# pathway's own cumulative-reconstruction PNGs; its CSV rows/columns are
# still written, since those two consumers still need them.
#
# Pattern-map figures (plot_region_regression_by_month()) have no separate
# LOYO variant -- LOYO diagnoses a fresh per-fold pattern internally but
# never saves/plots one -- so every pattern map this script produces is,
# by nature, an "in-sample" product; PLOT_SST_PATTERN_MAPS=False turns all
# of them off, for every pathway, in one switch.
PLOT_SST_PATTERN_MAPS = False
# Turns off the FOUR in-sample (non-LOYO) cumulative-reconstruction
# figures: plain global, plain tropical, WWV-trend-retained, SST-trend-
# retained. The LOYO cumulative-reconstruction figures (controlled by
# RUN_LOYO_CV_TEST, and by RUN_DETRENDED_TENDENCY_PATTERN_FIGURES for the
# plain pathway specifically) are unaffected by this toggle.
PLOT_IN_SAMPLE_CUMULATIVE = False
# Turns off the plain/detrended-tendency pathway's own cumulative-
# reconstruction figures ENTIRELY (both in-sample and LOYO), since its
# results were nearly identical to the WWV-trend-retained pathway's own
# (see the discussion this toggle followed from). The WWV-trend-retained
# and SST-trend-retained pathways' own figures are controlled separately,
# by RUN_TREND_RETAINED_PATTERN_VARIANT / RUN_SST_TREND_RETAINED_PATTERN_
# VARIANT above, and by PLOT_IN_SAMPLE_CUMULATIVE for their in-sample
# halves.
RUN_DETRENDED_TENDENCY_PATTERN_FIGURES = False

SHOW_PLOTS = False
if not SHOW_PLOTS:
    import matplotlib
    matplotlib.use("Agg")
import matplotlib.dates as mdates  # noqa: E402  (must follow the backend selection above)
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.lines import Line2D  # noqa: E402
from matplotlib.patches import Patch  # noqa: E402

try:
    import cartopy.crs as ccrs
    import cartopy.feature as cfeature
    HAVE_CARTOPY = True
except ImportError:
    HAVE_CARTOPY = False

# --------------------------------------------------------------------------
# Style -- diverging blue<->red from the project's dataviz palette, plus
# neutral chart chrome, matching plot_warm_water_volume.py.
# --------------------------------------------------------------------------

CHART_SURFACE = "#fcfcfb"
INK_PRIMARY = "#0b0b0b"
INK_SECONDARY = "#52514e"
INK_MUTED = "#898781"
GRIDLINE = "#e1e0d9"
AXIS_LINE = "#c3c2b7"
DIVERGING_CMAP = "RdBu_r"  # blue (cold/draw-down side) <-> red (warm/build-up side)
IMPLIED_COLOR = "#2a78d6"  # categorical slot 1 blue, for the SST-pattern-implied line
# Categorical line colors for plot_index_comparison() -- one per reference
# index (ONI, PDO, ...), in the order compare_pc_to_climate_indices()'s
# `indices` dict is given.
INDEX_LINE_COLORS = ["#2a78d6", "#c0521e", "#4c9a3f", "#8a4fbf"]


# --------------------------------------------------------------------------
# Download / load ERSST
# --------------------------------------------------------------------------


def _ensure_ersst_download(path: Path, url: str, force: bool = False) -> None:
    """Download `url` to `path` if it isn't already there (or force=True),
    with the same defensive checks used for the ORAS5 downloads: reject an
    empty response, auto-detect an HTML error page saved with a .nc name,
    and verify the NetCDF magic bytes before trusting the file.
    """
    if path.exists() and not force:
        size_mb = path.stat().st_size / 1e6
        print(f"Found existing {path} ({size_mb:.1f} MB) -- skipping download "
              f"(set FORCE_REDOWNLOAD=True to re-fetch).")
    else:
        print(f"Downloading {url} -> {path} (~155 MB, may take a few minutes)...")
        try:
            urllib.request.urlretrieve(url, path)
        except urllib.error.URLError as exc:
            sys.exit(
                f"Failed to download {url}: {exc}\n"
                "If your network blocks this host, download sst.mnmean.nc "
                "manually from https://psl.noaa.gov/data/gridded/data.noaa.ersst.v5.html "
                f"and place it at {path}."
            )
        print(f"Downloaded {path.stat().st_size / 1e6:.1f} MB.")

    with open(path, "rb") as f:
        head = f.read(8)

    if head == b"":
        sys.exit(f"{path} is empty (0 bytes) -- the download never retrieved any content.")
    if head.lstrip().startswith(b"<"):
        sys.exit(
            f"{path} looks like an HTML/XML error page, not NetCDF -- the "
            "download URL likely returned an error page. Try downloading "
            "sst.mnmean.nc manually (see the URL in the error above)."
        )
    is_classic = head[:3] == b"CDF"
    is_hdf5 = head[:8] == b"\x89HDF\r\n\x1a\n"
    if not (is_classic or is_hdf5):
        sys.exit(
            f"{path} doesn't start with a recognized NetCDF header "
            f"(got bytes {head!r}) -- the download is likely corrupt or "
            "truncated. Delete it and re-run, or set FORCE_REDOWNLOAD=True."
        )


def _check_netcdf_backends() -> None:
    missing = []
    try:
        import netCDF4  # noqa: F401
    except ImportError:
        missing.append("netCDF4")
    try:
        import h5netcdf  # noqa: F401
    except ImportError:
        missing.append("h5netcdf")
    if len(missing) == 2:
        sys.exit(
            "Neither netCDF4 nor h5netcdf is installed in "
            f"{sys.executable} -- xarray needs at least one NetCDF backend. "
            f"Install one with: {sys.executable} -m pip install netCDF4"
        )


def _ensure_index_download(path: Path, url: str, force: bool = False) -> None:
    """Same idea as _ensure_ersst_download() but for a small plain-text
    climate index file -- no NetCDF magic-byte check, just an empty-file
    and HTML-error-page check, since these files are a few KB of ascii.
    """
    if path.exists() and not force:
        print(f"Found existing {path} -- skipping download "
              f"(set FORCE_REDOWNLOAD_INDICES=True to re-fetch).")
        return
    path.parent.mkdir(parents=True, exist_ok=True)
    print(f"Downloading {url} -> {path}...")
    try:
        urllib.request.urlretrieve(url, path)
    except urllib.error.URLError as exc:
        sys.exit(
            f"Failed to download {url}: {exc}\n"
            f"If your network blocks this host, download it manually and place it at {path}."
        )
    text_head = path.read_text(errors="replace")[:200]
    if text_head.strip() == "":
        sys.exit(f"{path} is empty -- the download never retrieved any content.")
    if text_head.lstrip().startswith("<"):
        sys.exit(
            f"{path} looks like an HTML/XML error page, not a data file -- "
            "the download URL likely returned an error page. Try downloading "
            "it manually (see the URL in the error above)."
        )


def _parse_psl_index_ascii(text: str, index_name: str) -> pd.Series:
    """Parse a NOAA PSL-style 'year jan feb ... dec' ascii climate index
    file (the format used for ONI, Nino3.4, PDO, and most other indices at
    psl.noaa.gov/data/correlation/ and psl.noaa.gov/pdo/data/) into a
    monthly pd.Series indexed by month-start date.

    These files carry a header line and a block of citation/missing-value
    text after the data, both of which vary from index to index and can
    change with a site update -- rather than assume exact line numbers,
    this scans every line for "a 4-digit year followed by exactly 12
    numeric values" and uses whatever matches, in order, ignoring
    everything else. Values at or beyond INDEX_MISSING_VALUE_ABS_THRESHOLD
    in magnitude (the standard -99.9/-999.9-style missing-value sentinels
    these files use) become NaN.
    """
    row_pattern = re.compile(r"^\s*(\d{4})((?:\s+-?\d+\.?\d*){12})\s*$")
    dates, values = [], []
    for line in text.splitlines():
        m = row_pattern.match(line)
        if not m:
            continue
        year = int(m.group(1))
        for month, v in enumerate(m.group(2).split(), start=1):
            dates.append(pd.Timestamp(year=year, month=month, day=1))
            values.append(float(v))
    if not dates:
        raise ValueError(
            f"Couldn't find any 'year + 12 monthly values' rows while parsing the "
            f"downloaded {index_name} file -- its format may have changed from the "
            "standard NOAA PSL ascii layout this parser expects. Inspect the file "
            "by hand and adjust _parse_psl_index_ascii() if needed."
        )
    series = pd.Series(values, index=pd.DatetimeIndex(dates), name=index_name).sort_index()
    series = series.where(series.abs() < INDEX_MISSING_VALUE_ABS_THRESHOLD)
    return series[~series.index.duplicated(keep="last")]


def load_climate_index(path: Path, url: str, index_name: str, force: bool = False) -> pd.Series:
    """Download (if needed) and parse a NOAA PSL-style ascii climate index
    file into a monthly pd.Series. See _parse_psl_index_ascii() for the
    format assumptions -- worth a quick sanity check against a reference
    plot the first time you point this at a new URL.
    """
    _ensure_index_download(path, url, force=force)
    return _parse_psl_index_ascii(path.read_text(), index_name)


def load_ersst(path: Path) -> tuple[np.ndarray, np.ndarray, pd.DatetimeIndex, np.ndarray]:
    """Return (lon[nx], lat[ny], time[nt], sst[nt, ny, nx]) with lat sorted
    ascending (south to north) and any singleton leftover dimension (ERSST's
    files carry a length-1 'zlev' dimension for historical reasons) squeezed
    out. `sst` is in degC, NaN over land (ERSST's own fill value, which
    xarray converts to NaN automatically on open).
    """
    import xarray as xr

    ds = xr.open_dataset(path)
    if "zlev" in ds.dims:
        ds = ds.squeeze("zlev", drop=True)

    sst_var = "sst"
    if sst_var not in ds.data_vars:
        candidates = [v for v in ds.data_vars if ds[v].ndim >= 3]
        ds.close()
        sys.exit(
            f"{path} has no 'sst' variable (this script expects NOAA "
            "ERSSTv5's standard sst.mnmean.nc layout: a variable named "
            f"'sst' with dims time/lat/lon). Variables with >=3 dims found "
            f"in this file: {candidates or list(ds.data_vars)}. If your "
            "local copy uses a different variable name, change sst_var in "
            "load_ersst()."
        )

    ds = ds.sortby("lat")
    lon = ds["lon"].values
    lat = ds["lat"].values
    time = pd.DatetimeIndex(ds["time"].values)
    sst = ds[sst_var].values.astype(float)  # (time, lat, lon)
    ds.close()
    return lon, lat, time, sst


# --------------------------------------------------------------------------
# Core numeric routines (unit-tested against synthetic data separately --
# see the accompanying test in the development notes; identical logic here)
# --------------------------------------------------------------------------


def build_design_matrix(
    time_index: pd.DatetimeIndex, include_trend: bool = True
) -> tuple[np.ndarray, list[str]]:
    """12 monthly-climatology indicator columns, plus (if `include_trend`,
    the default) linear + quadratic trend terms (in years elapsed since
    time_index[0], so the trend terms are in degC/yr and degC/yr^2).

    `include_trend=False` drops the two trend columns entirely, leaving
    only the seasonal-climatology design -- used by the SST-TREND-RETAINED
    PATTERN DIAGNOSIS variant (see RUN_SST_TREND_RETAINED_PATTERN_
    VARIANT's own CONFIG comment) to remove ONLY the seasonal cycle from
    an SST field, deliberately leaving that field's own long-term trend in
    place for step 1's pattern diagnosis to see.
    """
    n = len(time_index)
    months = time_index.month.to_numpy()
    monthly = np.zeros((n, 12))
    for m in range(1, 13):
        monthly[:, m - 1] = (months == m).astype(float)
    if not include_trend:
        return monthly, [f"month_{m}" for m in range(1, 13)]
    years_elapsed = np.asarray((time_index - time_index[0]).days / 365.25)
    design = np.column_stack([monthly, years_elapsed, years_elapsed**2])
    names = [f"month_{m}" for m in range(1, 13)] + ["linear_yr", "quad_yr2"]
    return design, names


def fit_seasonal_trend(
    full_time: pd.DatetimeIndex,
    data_2d: np.ndarray,
    ref_start: str,
    ref_end: str,
    include_trend: bool = True,
) -> tuple[np.ndarray, np.ndarray]:
    """OLS-fit each column of `data_2d` (n_time, n_grid) against the
    seasonal+trend design matrix, using only rows within [ref_start,
    ref_end], then evaluate that fit across the FULL record and return
    (fitted_full, residual_full). Grid cells with a complete reference-
    period record are fit in one vectorized lstsq call; cells with a
    partial reference-period record (some but not all months present) fall
    back to an individual per-cell fit so a few missing months don't
    discard an otherwise-good ocean point; cells with no reference-period
    data at all (land) stay NaN throughout.

    `include_trend=False` (see build_design_matrix()) fits and removes
    ONLY the seasonal cycle, so `residual_full` keeps this field's own
    long-term trend -- the counterpart, on the SST side, to this script's
    real/undetrended WWV tendency: both leave a genuine secular trend in
    place instead of fitting it away first.
    """
    design_full, _ = build_design_matrix(full_time, include_trend=include_trend)
    in_ref = np.asarray(
        (full_time >= pd.Timestamp(ref_start)) & (full_time <= pd.Timestamp(ref_end))
    )
    design_ref = design_full[in_ref]
    data_ref = data_2d[in_ref]

    fitted_full = np.full_like(data_2d, np.nan)

    valid_ref = ~np.isnan(data_ref)
    any_valid_ref = valid_ref.any(axis=0)
    complete_ref = valid_ref.all(axis=0)

    if complete_ref.any():
        coeffs, *_ = np.linalg.lstsq(design_ref, data_ref[:, complete_ref], rcond=None)
        fitted_full[:, complete_ref] = design_full @ coeffs

    partial = any_valid_ref & ~complete_ref
    n_params = design_ref.shape[1]
    for j in np.flatnonzero(partial):
        rows = valid_ref[:, j]
        if rows.sum() < n_params:
            continue
        coeffs_j, *_ = np.linalg.lstsq(design_ref[rows], data_ref[rows, j], rcond=None)
        fitted_full[:, j] = design_full @ coeffs_j

    residual_full = data_2d - fitted_full
    return fitted_full, residual_full


def _vectorized_ols_columns(
    x_full: np.ndarray,
    y_2d: np.ndarray,
    compute_pvalue: bool = True,
) -> tuple[np.ndarray, np.ndarray | None, np.ndarray]:
    """Shared numeric core for regression_map() and the bootstrap's repeated
    per-column OLS: regress every column of `y_2d` (n_time, n_grid) onto the
    single shared series `x_full` (n_time,), letting each column's own valid
    (non-NaN) subset of months determine its own mean-centering -- exactly
    reproducing what a per-column loop of `x=x_full[valid]; x -= x.mean(); ...`
    would give, but fully vectorized across columns via masked sums (no
    Python-level loop over grid cells). This is the expensive step in the
    whole pipeline (one call per bootstrap draw over ~10-20k grid cells), so
    it's kept dependency-free (plain numpy/scipy, no pandas) and pvalue
    computation (which needs scipy.stats.t.sf over every cell) is skippable
    for the bootstrap, where only the slope map is actually used.

    Returns (slope, pvalue_or_None, n_used) as (n_grid,) arrays; NaN/0 where
    a column has <10 valid months or zero variance in x over its valid
    months (mirrors the original per-column loop's skip conditions).
    """
    valid_mask = ~np.isnan(y_2d)
    y_filled = np.where(valid_mask, y_2d, 0.0)
    n_used = valid_mask.sum(axis=0)

    with np.errstate(invalid="ignore", divide="ignore"):
        n_safe = np.where(n_used > 0, n_used, 1)
        mean_x_col = (valid_mask * x_full[:, None]).sum(axis=0) / n_safe
        mean_y_col = (valid_mask * y_filled).sum(axis=0) / n_safe

        x_centered = x_full[:, None] - mean_x_col[None, :]
        y_centered = y_filled - mean_y_col[None, :]

        sxx = (valid_mask * x_centered**2).sum(axis=0)
        sxy = (valid_mask * x_centered * y_centered).sum(axis=0)

        sxx_safe = np.where(sxx > 0, sxx, np.nan)
        slope = sxy / sxx_safe

        dof = n_used - 2
        bad = (n_used < 10) | (sxx <= 0) | (dof < 1)

        pvalue = None
        if compute_pvalue:
            resid = valid_mask * (y_centered - slope[None, :] * x_centered)
            ssr = (resid**2).sum(axis=0)
            dof_safe = np.where(dof >= 1, dof, np.nan)
            s2 = ssr / dof_safe
            se_slope = np.sqrt(s2 / sxx_safe)
            tval = np.where(se_slope > 0, slope / se_slope, np.inf)
            pvalue = 2 * stats.t.sf(np.abs(tval), dof_safe)
            pvalue = np.where(bad, np.nan, pvalue)

    slope = np.where(bad, np.nan, slope)
    n_used_out = np.where(bad, 0, n_used).astype(int)
    return slope, pvalue, n_used_out


def regression_map(
    predictor: pd.Series,
    sst_anom_2d: np.ndarray,
    sst_time: pd.DatetimeIndex,
) -> tuple[np.ndarray, np.ndarray, np.ndarray, int]:
    """Regress every column (grid cell) of `sst_anom_2d` (n_time, n_grid)
    onto `predictor` (a date-indexed Series, already standardized to unit
    std by the caller) over their common, non-missing months. Returns
    (slope_map, pvalue_map, n_used_map, n_common_predictor_months) -- NaN
    (land) columns and cells with <10 valid overlapping months stay NaN.
    """
    common_idx = predictor.index.intersection(sst_time)
    if len(common_idx) < 10:
        raise ValueError(f"Only {len(common_idx)} months of overlap between the predictor and SST record.")

    pred_aligned = predictor.reindex(common_idx).to_numpy(dtype=float)
    time_pos = sst_time.get_indexer(common_idx)
    sst_common = sst_anom_2d[time_pos, :]

    valid_pred = ~np.isnan(pred_aligned)
    pred_aligned = pred_aligned[valid_pred]
    sst_common = sst_common[valid_pred, :]
    x_full = pred_aligned - pred_aligned.mean()

    slope_map, pvalue_map, n_used_map = _vectorized_ols_columns(x_full, sst_common, compute_pvalue=True)
    return slope_map, pvalue_map, n_used_map, len(pred_aligned)


def detrend_linear_quadratic(series: pd.Series) -> pd.Series:
    """Remove a linear + quadratic trend in time from `series` (step 1 of
    the methodology above). Unlike fit_seasonal_trend's SST detrending,
    there's no separate reference period here -- WWV's own record (ORAS5,
    1960-present) is short enough that the trend is fit over the series'
    own non-missing months and evaluated at those same months. Returns the
    residual (same index as `series`, NaN where `series` was NaN).
    """
    t = np.asarray((series.index - series.index[0]).days / 365.25)
    design = np.column_stack([np.ones_like(t), t, t**2])
    y = series.to_numpy(dtype=float)
    valid = ~np.isnan(y)
    if valid.sum() < design.shape[1] + 1:
        raise ValueError(
            f"{series.name!r}: only {int(valid.sum())} non-missing months, "
            "not enough to fit a linear+quadratic trend."
        )
    coeffs, *_ = np.linalg.lstsq(design[valid], y[valid], rcond=None)
    fitted = design @ coeffs
    return pd.Series(y - fitted, index=series.index, name=f"{series.name}_detrended")


def build_trend_design_matrix(time_index: pd.DatetimeIndex) -> np.ndarray:
    """Intercept + linear + quadratic terms only, in years elapsed since
    time_index[0] -- the reduced design used by detrend_linear_quadratic_2d()
    below. Unlike build_design_matrix() (used for the SST field's ORIGINAL
    seasonal+trend removal), this doesn't need the 12 monthly-climatology
    indicator columns, since the field being detrended here (sst_anom_2d)
    has already had its seasonal cycle removed by fit_seasonal_trend().
    """
    years_elapsed = np.asarray((time_index - time_index[0]).days / 365.25)
    return np.column_stack([np.ones_like(years_elapsed), years_elapsed, years_elapsed**2])


def detrend_linear_quadratic_2d(
    time_index: pd.DatetimeIndex,
    data_2d: np.ndarray,
) -> np.ndarray:
    """Field-wide analogue of detrend_linear_quadratic() above -- this
    script's MATCHED-PERIOD DETRENDING VARIANT (see module docstring):
    removes an INDEPENDENT linear + quadratic trend in time from EVERY
    column (grid cell) of `data_2d` (n_time, n_grid), each fit over that
    column's own non-missing months -- its own full period of record, not a
    separate/distant reference period like fit_seasonal_trend()'s SST
    seasonal+trend removal -- and evaluated at those same months. Returns an
    array the same shape as `data_2d`.

    Grid cells with a complete record are fit in one vectorized lstsq call
    (mirrors fit_seasonal_trend()'s fast path for its own reference-period
    fit); cells with a partial record (a few missing months here and there)
    fall back to an individual per-cell fit; cells with fewer valid months
    than there are design columns (constant-NaN land cells, or any cell with
    almost no data) are left entirely NaN in the output, same as they
    already were on input.
    """
    design = build_trend_design_matrix(time_index)
    n_params = design.shape[1]

    fitted = np.full_like(data_2d, np.nan)
    valid = ~np.isnan(data_2d)
    any_valid = valid.any(axis=0)
    complete = valid.all(axis=0)

    if complete.any():
        coeffs, *_ = np.linalg.lstsq(design, data_2d[:, complete], rcond=None)
        fitted[:, complete] = design @ coeffs

    partial = any_valid & ~complete
    for j in np.flatnonzero(partial):
        rows = valid[:, j]
        if rows.sum() <= n_params:
            continue
        coeffs_j, *_ = np.linalg.lstsq(design[rows], data_2d[rows, j], rcond=None)
        fitted[:, j] = design @ coeffs_j

    return data_2d - fitted


def centered_diff(series: pd.Series, dt_months: float = 1.0) -> pd.Series:
    """Centered time finite difference of `series` -- identical logic to
    plot_warm_water_volume.compute_centered_diff, duplicated here (applied
    to a single Series rather than a whole DataFrame) so this script stays
    runnable on its own. `series` must already be on a continuous monthly
    grid (see main() -- it's reindexed before this is called) so positional
    neighbors really are 1 month apart.
    """
    y = series.to_numpy(dtype=float)
    d = np.full_like(y, np.nan)
    d[1:-1] = (y[2:] - y[:-2]) / (2.0 * dt_months)
    return pd.Series(d, index=series.index, name=f"{series.name}_ddt")


def project_onto_pattern(
    pattern_flat: np.ndarray,
    sst_anom_2d: np.ndarray,
    restrict_mask: np.ndarray | None = None,
) -> np.ndarray:
    """Step 2 of the methodology above: at every month t, find the
    least-squares scalar amplitude PC(t) that best reconstructs
    sst_anom_2d[t, :] as PC(t) * pattern_flat, restricted to the grid
    cells where pattern_flat is defined (non-NaN -- i.e. ocean cells the
    regression map actually fit). This is exactly the projection used to
    build a Principal Component time series from an EOF spatial pattern:

        PC(t) = sum_x[pattern(x) * SST(t,x)] / sum_x[pattern(x)^2]

    with the sums restricted, per month, to grid cells valid in both the
    pattern and that month's SST field (handles any stray missing SST
    months without discarding the whole month). Since pattern_flat is in
    degC per 1 predictor-std, PC(t) comes out in the same "predictor
    std-equivalent" units.

    `restrict_mask`, if given, is a boolean array the same shape as
    `pattern_flat` (True = include). It further restricts BOTH the
    pattern and the SST data going into the projection -- e.g. main()
    passes a tropical-latitude-band mask to build a PC time series using
    only tropical SST, without touching how the pattern itself was
    diagnosed (that stays whatever slope_flat already is, unchanged).
    Grid cells outside the mask contribute to neither the numerator nor
    denominator, i.e. they simply aren't "used to create the time series."
    """
    valid_pattern = ~np.isnan(pattern_flat)
    if restrict_mask is not None:
        valid_pattern = valid_pattern & restrict_mask
    p = np.where(valid_pattern, pattern_flat, 0.0)
    row_valid = (~np.isnan(sst_anom_2d)) & valid_pattern[None, :]
    data = np.where(np.isnan(sst_anom_2d), 0.0, sst_anom_2d)

    numer = (data * p[None, :]).sum(axis=1)
    denom = (row_valid * (p[None, :] ** 2)).sum(axis=1)
    with np.errstate(invalid="ignore", divide="ignore"):
        pc = numer / denom
    pc[denom == 0] = np.nan
    return pc


_MONTH_NAMES = ["Jan", "Feb", "Mar", "Apr", "May", "Jun",
                "Jul", "Aug", "Sep", "Oct", "Nov", "Dec"]


def _month_window(month: int, radius: int = MONTH_WINDOW_RADIUS) -> list[int]:
    """The `2*radius+1` calendar months centered on `month` (1=Jan..12=Dec),
    in chronological order, wrapping around the Dec/Jan boundary. radius=0
    returns just [month] itself; radius=1 (the default, MONTH_WINDOW_RADIUS)
    returns e.g. [12, 1, 2] for January (Dec, Jan, Feb)."""
    return [((month - 1 + offset) % 12) + 1 for offset in range(-radius, radius + 1)]


def _month_window_label(month: int, radius: int = MONTH_WINDOW_RADIUS) -> str:
    """Human-readable window label, e.g. 'Dec-Jan-Feb' for month=1, radius=1;
    just 'Jan' when radius=0."""
    return "-".join(_MONTH_NAMES[m - 1] for m in _month_window(month, radius))


def regression_map_by_month(
    predictor: pd.Series,
    sst_anom_2d: np.ndarray,
    sst_time: pd.DatetimeIndex,
    window_radius: int = MONTH_WINDOW_RADIUS,
    exclude_years: set[int] | None = None,
) -> dict[int, dict]:
    """Step 1 of the methodology above, run separately for each calendar
    month (see the module docstring's MONTH-STRATIFIED PATTERN DIAGNOSIS
    section): the SST configuration that favors WWV building up or drawing
    down plausibly varies by season, so this diagnoses up to 12 separate
    patterns -- one per calendar month -- instead of pooling every month
    into a single regression_map() call.

    For each calendar month m (1=Jan .. 12=Dec), restricts `predictor` to
    a CENTERED WINDOW of `2*window_radius+1` calendar months around m (see
    _month_window()) -- e.g. with the default window_radius=1, m=1
    (January) pools December+January+February -- before calling
    regression_map(). SST's side of the fit is automatically restricted to
    the same months too, since regression_map() intersects the predictor's
    and `sst_time`'s DatetimeIndex before regressing, so no separate
    slicing of `sst_anom_2d` is needed here. window_radius=0 recovers the
    original single-calendar-month-only behavior. The window is centered
    on and keyed by month m regardless of radius -- project_onto_monthly_
    patterns() still projects month m's SST onto this month-m pattern only,
    never onto a neighboring month's. A month with no predictor values at
    all in its window (shouldn't happen for a continuous multi-year
    record, but checked defensively) is simply omitted from the result.

    `exclude_years`, if given, drops every predictor value whose calendar
    YEAR is in that set before anything else -- used by
    project_onto_monthly_patterns_loyo() (see the module docstring's
    LEAVE-ONE-YEAR-OUT CROSS-VALIDATED SKILL CHECK section) to diagnose a
    calendar year's patterns from every OTHER year's data only, so that
    year's own projection is genuinely out-of-sample. Excluding SST's side
    needs no separate handling either, for the same intersection-based
    reason window restriction doesn't.

    Returns {month: {"slope": (n_grid,), "pvalue": (n_grid,),
    "n_used": (n_grid,), "n_common": int, "window_months": [int, ...]}} --
    the same four things regression_map() returns plus the window actually
    used, keyed by calendar month. With window_radius=1, each month's
    "n_common" is roughly 3*N_YEARS (three months per year) rather than
    the single-month ~N_YEARS window_radius=0 would see, or the pooled
    12*N_YEARS regression_map() would see over the whole record -- more
    samples than the single-month version, but still much less than fully
    pooled, which is exactly why the Monte Carlo significance tests are
    off while this is explored (see RUN_BOOTSTRAP_TEST/RUN_DIVERGENCE_
    TEST's own CONFIG comments).
    """
    if exclude_years:
        keep = ~np.isin(predictor.index.year.to_numpy(), list(exclude_years))
        predictor = predictor[keep]
    months = predictor.index.month.to_numpy()
    result: dict[int, dict] = {}
    for month in range(1, 13):
        window_months = _month_window(month, window_radius)
        predictor_m = predictor[np.isin(months, window_months)]
        if predictor_m.empty:
            continue
        slope_flat, pvalue_flat, n_used_flat, n_common = regression_map(
            predictor_m, sst_anom_2d, sst_time
        )
        result[month] = {
            "slope": slope_flat,
            "pvalue": pvalue_flat,
            "n_used": n_used_flat,
            "n_common": n_common,
            "window_months": window_months,
        }
    return result


def project_onto_monthly_patterns_loyo(
    predictor: pd.Series,
    sst_anom_2d_diag: np.ndarray,
    sst_anom_2d_proj: np.ndarray,
    sst_time: pd.DatetimeIndex,
    window_radius: int = MONTH_WINDOW_RADIUS,
    buffer_years: int = LOYO_BUFFER_YEARS,
    tropical_mask: np.ndarray | None = None,
    band_z: float | None = LOYO_BAND_Z,
    progress_label: str | None = None,
    progress_every: int = 10,
) -> dict:
    """Leave-one-YEAR-out cross-validated version of step 1'+2' together
    (see the module docstring's LEAVE-ONE-YEAR-OUT CROSS-VALIDATED SKILL
    CHECK section): for every calendar year Y present in `sst_time`,
    diagnoses all 12 monthly windowed patterns using every OTHER year's
    data (regression_map_by_month(..., exclude_years={Y-buffer_years..
    Y+buffer_years})), then projects ONLY year Y's own SST rows onto that
    Y-excluded pattern set (still one calendar month projecting onto its
    own pattern, never a neighbor's) -- so every output timestep is a
    genuinely out-of-sample projection: the year it comes from never
    contributed to the pattern used to build it.

    Diagnosis always uses `sst_anom_2d_diag` (the unfiltered field,
    matching this script's usual step 1); projection always uses
    `sst_anom_2d_proj` (the further-detrended field, matching this
    script's usual step 2) -- the same two-field split as the non-cross-
    validated pathway, just repeated once per held-out year. Both a global
    and a tropical-restricted (`tropical_mask`) projection are computed
    from the SAME per-fold diagnosis (the expensive part), since the
    projection itself is cheap.

    Excluding only ONE year at a time (buffer_years=0, the default) keeps
    the patterns used for adjacent years' evaluation nearly identical to
    each other and to the full-record pattern (removing 1 year out of a
    multi-decade record barely moves a regression fit), which is what
    keeps the reassembled PC(t) series from jumping around at fold
    boundaries the way a small number of large folds (e.g. a 50/50 split)
    could -- directly the continuity concern this design was chosen to
    address. It does NOT, however, fully eliminate cross-year leakage
    where a real event (e.g. an ENSO episode) straddles a Dec/Jan boundary
    and so still partly informs an immediately adjacent training year;
    LOYO_BUFFER_YEARS widens the exclusion window around each held-out
    year if that turns out to matter.

    PATTERN-UNCERTAINTY BAND (see the module docstring's LEAVE-ONE-YEAR-
    OUT PATTERN UNCERTAINTY BAND section): if `band_z` is not None (the
    default, LOYO_BAND_Z=1.96 for an approximate 95% range), this ALSO
    computes, per calendar month and grid cell, the standard deviation of
    the diagnosed pattern ACROSS every fold (every held-out year's own
    out-of-fold pattern for that month) -- the empirical spread of "what
    pattern would you get if a different year had been left out" -- and
    reprojects each year using its OWN fold pattern shifted by
    +/- band_z * that standard deviation at every grid cell, producing
    "high" and "low" companion PC(t) series alongside the central one.
    Pass band_z=None to skip this (saves the extra bookkeeping and
    reprojection, not the diagnosis itself, which is unavoidable either
    way).

    Returns a dict: {"pc_global": (n_time,), "pc_tropical": (n_time,) or
    all-NaN if `tropical_mask` is None} always; ALSO, if band_z is not
    None: "pc_global_high"/"pc_global_low" (and the tropical equivalents,
    all-NaN if `tropical_mask` is None), plus "pattern_std_by_month"
    ({month: (n_grid,) array}) for anyone who wants the spatial spread
    itself rather than just its effect on PC(t). Every (n_time,) array is
    aligned with `sst_time`, NaN wherever a year had no predictor coverage
    to diagnose from (shouldn't happen on a continuous record).
    """
    n_time = sst_anom_2d_proj.shape[0]
    pc_global = np.full(n_time, np.nan)
    pc_tropical = np.full(n_time, np.nan)
    sst_years = sst_time.year.to_numpy()
    # Fold years are restricted to years the PREDICTOR actually has data in,
    # not every year present in `sst_time` -- ERSST's own SST record runs
    # 1854-present, far longer than most predictors' (e.g. WWV, 1979/1980-
    # present) coverage. regression_map_by_month()'s own exclude_years
    # logic only ever drops predictor rows, so "excluding" a year with no
    # predictor data in it changes nothing -- it would just refit the exact
    # same pattern as every other such year, for no benefit. Restricting
    # the loop to years with real predictor coverage is a pure speed
    # improvement: every excluded-but-empty fold year's output is never
    # used downstream anyway, since the skill regression that consumes
    # pc_global/pc_tropical only ever looks at rows where the real
    # predictor also has a value, and a predictor-free year supplies none.
    predictor_years = np.unique(predictor.dropna().index.year.to_numpy())
    years = np.intersect1d(np.unique(sst_years), predictor_years)

    # Retained across the fold loop only when a band is wanted, so a plain
    # band_z=None call (e.g. quick iteration) doesn't pay this memory cost.
    fold_patterns: dict[int, dict[int, np.ndarray]] | None = {} if band_z is not None else None

    for i, year in enumerate(years):
        exclude_years = {int(year) + off for off in range(-buffer_years, buffer_years + 1)}
        monthly_excl = regression_map_by_month(
            predictor, sst_anom_2d_diag, sst_time,
            window_radius=window_radius, exclude_years=exclude_years,
        )
        slope_by_month_excl = {mo: r["slope"] for mo, r in monthly_excl.items()}
        if fold_patterns is not None:
            fold_patterns[int(year)] = slope_by_month_excl
        rows_year = sst_years == year
        if not np.any(rows_year):
            continue
        pc_global[rows_year] = project_onto_monthly_patterns(
            slope_by_month_excl, sst_anom_2d_proj[rows_year, :], sst_time[rows_year],
        )
        if tropical_mask is not None:
            pc_tropical[rows_year] = project_onto_monthly_patterns(
                slope_by_month_excl, sst_anom_2d_proj[rows_year, :], sst_time[rows_year],
                restrict_mask=tropical_mask,
            )
        if progress_label and progress_every and (i + 1) % progress_every == 0:
            print(f"    {progress_label}: LOYO fold {i + 1}/{len(years)} (year {int(year)}) done")

    result = {"pc_global": pc_global, "pc_tropical": pc_tropical}
    if band_z is None:
        return result

    # Cross-fold standard deviation of each calendar month's diagnosed
    # pattern, per grid cell. NOT a formal delete-1 jackknife standard
    # error (which would rescale this by sqrt(N-1) to estimate the full-
    # sample pattern's own uncertainty) -- this is the plainer, more
    # literal "how much does the pattern actually move across folds,"
    # which is what gets added to/subtracted from each year's own pattern
    # below. With fewer than 2 folds contributing to some month (shouldn't
    # happen on a continuous multi-year record, but can on a very short one,
    # or one very small edge case: a record spanning a single calendar year,
    # where excluding "the held-out year" excludes everything), that
    # month's std falls back to zero (no band for that month, not a crash).
    n_grid = sst_anom_2d_proj.shape[1]
    pattern_std_by_month: dict[int, np.ndarray] = {}
    for month in range(1, 13):
        month_patterns = [fold_patterns[y][month] for y in fold_patterns if month in fold_patterns[y]]
        if len(month_patterns) > 1:
            pattern_std_by_month[month] = np.std(np.stack(month_patterns), axis=0, ddof=1)
        else:
            pattern_std_by_month[month] = np.zeros(n_grid)
    result["pattern_std_by_month"] = pattern_std_by_month

    pc_global_high = np.full(n_time, np.nan)
    pc_global_low = np.full(n_time, np.nan)
    pc_tropical_high = np.full(n_time, np.nan)
    pc_tropical_low = np.full(n_time, np.nan)

    for year, slope_by_month_excl in fold_patterns.items():
        rows_year = sst_years == year
        if not np.any(rows_year):
            continue
        pattern_high = {mo: slope_by_month_excl[mo] + band_z * pattern_std_by_month[mo] for mo in slope_by_month_excl}
        pattern_low = {mo: slope_by_month_excl[mo] - band_z * pattern_std_by_month[mo] for mo in slope_by_month_excl}
        pc_global_high[rows_year] = project_onto_monthly_patterns(
            pattern_high, sst_anom_2d_proj[rows_year, :], sst_time[rows_year],
        )
        pc_global_low[rows_year] = project_onto_monthly_patterns(
            pattern_low, sst_anom_2d_proj[rows_year, :], sst_time[rows_year],
        )
        if tropical_mask is not None:
            pc_tropical_high[rows_year] = project_onto_monthly_patterns(
                pattern_high, sst_anom_2d_proj[rows_year, :], sst_time[rows_year], restrict_mask=tropical_mask,
            )
            pc_tropical_low[rows_year] = project_onto_monthly_patterns(
                pattern_low, sst_anom_2d_proj[rows_year, :], sst_time[rows_year], restrict_mask=tropical_mask,
            )

    result["pc_global_high"] = pc_global_high
    result["pc_global_low"] = pc_global_low
    result["pc_tropical_high"] = pc_tropical_high
    result["pc_tropical_low"] = pc_tropical_low
    return result


def _lag1_autocorr(x: np.ndarray) -> float:
    """Lag-1 autocorrelation of a 1-D array, after removing its mean."""
    xc = x - x.mean()
    denom = np.sum(xc**2)
    if denom == 0:
        return 0.0
    return float(np.sum(xc[:-1] * xc[1:]) / denom)


def _effective_n(x: np.ndarray, y: np.ndarray) -> float:
    """Bretherton et al. (1999)-style effective sample size for the
    correlation/regression between two autocorrelated series:

        n_eff = n * (1 - r1x*r1y) / (1 + r1x*r1y)

    where r1x, r1y are each series' own lag-1 autocorrelation. Clamped to
    [2, n] so a degenerate estimate (e.g. from strong negative
    autocorrelation) can't produce a nonsensical effective sample size.
    """
    n = len(x)
    r1x, r1y = _lag1_autocorr(x), _lag1_autocorr(y)
    denom = 1 + r1x * r1y
    n_eff = n * (1 - r1x * r1y) / denom if denom > 0 else float(n)
    return float(np.clip(n_eff, 2.0, n))


def _gauss_sigma_months(period_years: float) -> float:
    """Sigma (months) of a Gaussian low-pass whose half-amplitude period is
    `period_years`: exp(-2*pi^2*sigma^2*f^2) = 0.5  ->  sigma = T / 5.337."""
    return period_years * 12.0 / 5.337


def _lowpass_nan(values: np.ndarray, sigma_months: float,
                 min_weight: float = SLOPE_BAND_EDGE_MIN_WEIGHT) -> np.ndarray:
    """NaN-aware Gaussian low-pass (normalised convolution); NaN where the kernel
    mass lying on valid data is below `min_weight` (record edges and gaps)."""
    values = np.asarray(values, dtype=float)
    valid = np.isfinite(values)
    num = ndimage.gaussian_filter1d(np.where(valid, values, 0.0), sigma_months, mode="constant", truncate=3.0)
    den = ndimage.gaussian_filter1d(valid.astype(float), sigma_months, mode="constant", truncate=3.0)
    with np.errstate(invalid="ignore", divide="ignore"):
        out = num / den
    out[den < min_weight] = np.nan
    return out


def bandpass_nan(values: np.ndarray, band_years: tuple[float, float]) -> np.ndarray:
    """Smooth band-pass of a regular monthly series: low-pass at band_years[0]
    minus low-pass at band_years[1] (periods in years; keeps roughly
    band_years[0] < period < band_years[1]). NaN where either low-pass is NaN."""
    lo, hi = band_years
    if not (0 < lo < hi):
        raise ValueError(f"band_years must satisfy 0 < low < high, got {band_years!r}")
    return _lowpass_nan(values, _gauss_sigma_months(lo)) - _lowpass_nan(values, _gauss_sigma_months(hi))


def band_scaled_slope(predictor: pd.Series, target: pd.Series, band_years: tuple[float, float]) -> dict | None:
    """OLS slope of the band-passed `target` on the band-passed `predictor`
    (see SLOPE_FIT_BAND_YEARS). Series are placed on the regular month-start
    grid spanning their common range before filtering, so gaps stay gaps.
    Returns {"slope", "r", "n", "band_years"} or None if fewer than 24 usable
    band-passed months (record too short for the band) or zero PC variance."""
    common = predictor.index.intersection(target.index).sort_values()
    if len(common) < 24:
        return None
    grid = pd.date_range(common[0], common[-1], freq="MS")
    x = predictor.reindex(grid).to_numpy(dtype=float)
    y = target.reindex(grid).to_numpy(dtype=float)
    both = np.isfinite(x) & np.isfinite(y)
    xb = bandpass_nan(np.where(both, x, np.nan), band_years)
    yb = bandpass_nan(np.where(both, y, np.nan), band_years)
    ok = both & np.isfinite(xb) & np.isfinite(yb)
    if ok.sum() < 24:
        return None
    xc = xb[ok] - xb[ok].mean()
    yc = yb[ok] - yb[ok].mean()
    sxx = float(np.sum(xc ** 2))
    if sxx <= 0 or float(np.sum(yc ** 2)) <= 0:
        return None
    return {"slope": float(np.sum(xc * yc) / sxx), "r": float(np.corrcoef(xc, yc)[0, 1]),
            "n": int(ok.sum()), "band_years": tuple(band_years)}


def regress_timeseries_with_autocorr_pvalue(
    predictor: pd.Series, target: pd.Series, slope_band_years: tuple[float, float] | None | str = "default",
) -> dict:
    """Same fit as regress_timeseries() (identical slope, intercept, r,
    r2), but ALSO adds an autocorrelation-adjusted p-value ("n_eff",
    "pvalue_autocorr_adj") using the effective-sample-size correction in
    _effective_n(). regress_timeseries()'s own p-value assumes i.i.d.
    residuals, which understates the true uncertainty for the highly
    autocorrelated series in this pipeline (WWV tendency and the SST-
    pattern PC both vary on multi-month timescales). Used for the LOYO
    cross-validated skill check (see the module docstring's LEAVE-ONE-
    YEAR-OUT CROSS-VALIDATED SKILL CHECK section): cross-validation
    already removes the pattern-search circularity a full Monte Carlo
    null exists to guard against, but not this separate, ordinary
    autocorrelation problem every OLS significance test has to deal with.
    This is an approximate, analytic fix -- not as rigorous as a full
    block-bootstrap or phase-randomization null -- appropriate for now
    while that Monte Carlo machinery is reworked for month-stratified
    diagnosis (see RUN_BOOTSTRAP_TEST/RUN_DIVERGENCE_TEST's own CONFIG
    comments).

    SCALING SLOPE: `fit["slope"]` is the full-series OLS slope unless
    SLOPE_FIT_BAND_YEARS (or `slope_band_years`, overriding it per call; None =
    full series) is set, in which case it is the slope of the BAND-PASSED target
    on the band-passed predictor (see band_scaled_slope()). The full-series slope
    is always kept as fit["slope_full"], the basis as fit["slope_basis"], and the
    band-limited correlation as fit["r_band"]. r, r2, pvalue and
    pvalue_autocorr_adj are always the full-series statistics.
    """
    fit = regress_timeseries(predictor, target)
    common = predictor.index.intersection(target.index)
    x = predictor.reindex(common).to_numpy(dtype=float)
    y = target.reindex(common).to_numpy(dtype=float)
    valid = ~np.isnan(x) & ~np.isnan(y)
    x, y = x[valid], y[valid]
    n = len(x)
    n_eff = _effective_n(x, y)
    dof_eff = n_eff - 2
    xc, yc = x - x.mean(), y - y.mean()
    sxx = np.sum(xc**2)
    resid = yc - fit["slope"] * xc
    dof_raw = n - 2
    s2 = np.sum(resid**2) / dof_raw if dof_raw > 0 else np.nan
    se_slope = np.sqrt(s2 / sxx) if s2 > 0 else 0.0
    tval = fit["slope"] / se_slope if se_slope > 0 else np.inf
    pval_eff = 2 * stats.t.sf(np.abs(tval), dof_eff) if dof_eff > 0 else np.nan
    fit["n_eff"] = n_eff
    fit["pvalue_autocorr_adj"] = pval_eff

    # SCALING SLOPE (see SLOPE_FIT_BAND_YEARS). r/r2/pvalues above stay full-series.
    band = SLOPE_FIT_BAND_YEARS if isinstance(slope_band_years, str) else slope_band_years
    fit["slope_full"] = fit["slope"]
    fit["slope_band_years"] = None
    fit["slope_basis"] = "full series"
    if band is not None:
        bs = band_scaled_slope(predictor, target, band)
        if bs is None:
            print(f"    [warning] band-limited slope ({band[0]:g}-{band[1]:g} yr) could not be estimated "
                  f"(record too short or gappy); using the full-series slope instead.")
        else:
            fit["slope"] = bs["slope"]
            fit["slope_band_years"] = tuple(band)
            fit["slope_basis"] = f"{band[0]:g}-{band[1]:g} yr band"
            fit["r_band"] = bs["r"]
            fit["n_band"] = bs["n"]
    return fit


def regress_timeseries_multivariate(predictors: dict[str, pd.Series], target: pd.Series) -> dict:
    """Multiple linear regression: target ~ intercept + sum_i(slope_i *
    predictors[i]), fit JOINTLY by ordinary least squares over the
    predictors' and target's common, non-missing months.

    Built for combining two (or more) otherwise-separate univariate
    reconstructions elsewhere in this pipeline (e.g. the SST-pattern PC(t)
    and the solar index in sst_solar_combined_wwv_regression.py) into one
    coherent decomposition. A joint fit is NOT the same as running
    regress_timeseries() against each predictor separately and adding the
    results: (1) each predictor's slope here is its effect HOLDING THE
    OTHER PREDICTOR(S) CONSTANT, which can differ from its own separate
    univariate slope if the predictors are correlated with each other; (2)
    there is a single SHARED intercept, rather than one per predictor --
    naively summing two separately-fit implied curves would double-count
    the intercept, since build_implied_cumulative()'s TREND-BY-CONSTRUCTION
    CAVEAT (intercept ~= mean(target) for any zero-mean predictor) applies
    independently to EACH separate fit.

    Returns a dict:
      "intercept": float, the single shared intercept.
      "slope": {predictor_name: coefficient}, one per key in `predictors`.
      "pvalue": {predictor_name: two-sided p-value} on that predictor's
        OWN coefficient (t-test, other predictors' coefficients held
        fixed) -- ordinary OLS analytic p-values assuming i.i.d. residuals,
        NOT autocorrelation-adjusted the way
        regress_timeseries_with_autocorr_pvalue() adjusts the univariate
        case elsewhere in this pipeline. Treat these as optimistic/
        lower-bound significance for the same reason noted there: this
        pipeline's series are autocorrelated on multi-month timescales.
      "r2": overall fraction of the target's variance explained by the
        joint fit (both predictors together).
      "n": number of common, non-missing months used.

    Raises ValueError if there isn't enough overlapping data to fit
    reliably (fewer than 10 months per fitted coefficient, including the
    intercept).
    """
    names = list(predictors.keys())
    k = len(names)
    common = target.index
    for p in predictors.values():
        common = common.intersection(p.index)
    y = target.reindex(common).to_numpy(dtype=float)
    x_cols = [predictors[name].reindex(common).to_numpy(dtype=float) for name in names]
    valid = ~np.isnan(y)
    for col in x_cols:
        valid &= ~np.isnan(col)
    y = y[valid]
    x_cols = [col[valid] for col in x_cols]
    n = len(y)
    if n < 10 * (k + 1):
        raise ValueError(
            f"Only {n} overlapping non-missing months across {k} predictor(s) + target -- "
            f"too few to fit a {k}-predictor joint regression reliably."
        )

    X = np.column_stack([np.ones(n)] + x_cols)
    beta, _, _, _ = np.linalg.lstsq(X, y, rcond=None)
    y_hat = X @ beta
    resid = y - y_hat
    dof = n - (k + 1)
    ss_res = float(np.sum(resid**2))
    ss_tot = float(np.sum((y - y.mean()) ** 2))
    r2 = 1.0 - ss_res / ss_tot if ss_tot > 0 else float("nan")

    s2 = ss_res / dof if dof > 0 else float("nan")
    try:
        xtx_inv = np.linalg.inv(X.T @ X)
        se = np.sqrt(np.clip(np.diag(s2 * xtx_inv), 0, None)) if s2 == s2 else np.full(k + 1, np.nan)
    except np.linalg.LinAlgError:
        se = np.full(k + 1, np.nan)
    with np.errstate(divide="ignore", invalid="ignore"):
        tvals = np.where(se > 0, beta / se, np.inf)
    pvals = 2 * stats.t.sf(np.abs(tvals), dof) if dof > 0 else np.full(k + 1, np.nan)

    return {
        "intercept": float(beta[0]),
        "slope": {name: float(beta[i + 1]) for i, name in enumerate(names)},
        "pvalue": {name: float(pvals[i + 1]) for i, name in enumerate(names)},
        "r2": float(r2),
        "n": n,
    }


def build_joint_implied_cumulative(
    predictors: dict[str, pd.Series],
    original_tendency: pd.Series,
    fit: dict,
) -> tuple[pd.Series, pd.Series]:
    """Multi-predictor analog of build_implied_cumulative(): reconstructs
    'actual' (cumulative sum of the real tendency) and 'implied'
    (cumulative sum of sum_i(slope_i * predictors[i]), using `fit` from
    regress_timeseries_multivariate()), both zeroed at t=0.
    `fit["intercept"]`, if present, is deliberately ignored here (see
    build_implied_cumulative()'s WHY THE INTERCEPT IS EXCLUDED note) --
    this is the SUM-of-components curve, the joint-fit analog of summing
    two already-slope-only single-predictor curves together, which this
    function does directly and correctly (rather than requiring the
    caller to add two separately-built cumulative Series, which would
    only be safe because they already share a common index here).

    A single predictor's own component curve (to show that predictor's
    contribution ALONE, not summed with the other) is not this function's
    job -- build it with the ordinary build_implied_cumulative(
    predictors[name], original_tendency, {"slope": fit["slope"][name]})
    instead.
    """
    common = original_tendency.index
    for p in predictors.values():
        common = common.intersection(p.index)
    common = common.sort_values()

    actual_tendency = original_tendency.reindex(common)
    implied_tendency = pd.Series(0.0, index=common)
    for name, series in predictors.items():
        implied_tendency = implied_tendency + fit["slope"][name] * series.reindex(common)

    actual_cum = actual_tendency.fillna(0.0).cumsum()
    implied_cum = implied_tendency.fillna(0.0).cumsum()
    actual_cum = actual_cum - actual_cum.iloc[0]
    implied_cum = implied_cum - implied_cum.iloc[0]
    return actual_cum, implied_cum


def project_onto_monthly_patterns(
    slope_by_month: dict[int, np.ndarray],
    sst_anom_2d: np.ndarray,
    sst_time: pd.DatetimeIndex,
    restrict_mask: np.ndarray | None = None,
) -> np.ndarray:
    """Step 2 of the methodology above, run separately for each calendar
    month (see the module docstring's MONTH-STRATIFIED PATTERN DIAGNOSIS
    section): PC(t) at every month t is built by projecting that month's
    SST onto THAT SAME CALENDAR MONTH's own diagnosed pattern (e.g. every
    January uses the January pattern, never the July one) rather than one
    shared pattern for every month, as project_onto_pattern() alone would.
    In THIS script, `sst_anom_2d` here is the FURTHER-DETRENDED projection
    field (see detrend_linear_quadratic_2d() and the MATCHED-PERIOD
    DETRENDING VARIANT section) -- step 1's diagnosis still runs against
    the unfiltered field, exactly as regression_map_by_month() is called
    in main().

    `slope_by_month` is regression_map_by_month()'s per-month "slope"
    arrays (or a filtered/derived version of them), keyed by calendar
    month 1-12. For each month present, this slices out just that month's
    rows of `sst_anom_2d` (identified from `sst_time`'s own calendar
    month, not by position) and calls project_onto_pattern() on that
    slice with that month's pattern -- reusing its exact per-month
    least-squares formula and `restrict_mask` handling unchanged -- then
    reassembles every month's result back into one (n_time,) array in the
    original time order. A month missing from `slope_by_month` leaves NaN
    at every one of that month's timesteps in the output (should not
    normally happen if `slope_by_month` came from regression_map_by_month()
    on a continuous multi-year record).
    """
    n_time = sst_anom_2d.shape[0]
    pc = np.full(n_time, np.nan)
    months = sst_time.month.to_numpy()
    for month, pattern in slope_by_month.items():
        rows = months == month
        if not np.any(rows):
            continue
        pc[rows] = project_onto_pattern(pattern, sst_anom_2d[rows, :], restrict_mask=restrict_mask)
    return pc


def regress_timeseries(predictor: pd.Series, target: pd.Series) -> dict:
    """Step 3 of the methodology above: simple OLS of target ~ a +
    b*predictor over their common, non-missing months. Returns a dict with
    slope, intercept, correlation r, r-squared (fraction of the TARGET's
    variance explained -- step 4), a two-sided p-value on the slope
    (t-test), and n.
    """
    common = predictor.index.intersection(target.index)
    x = predictor.reindex(common).to_numpy(dtype=float)
    y = target.reindex(common).to_numpy(dtype=float)
    valid = ~np.isnan(x) & ~np.isnan(y)
    x, y = x[valid], y[valid]
    n = len(x)
    if n < 10:
        raise ValueError(f"Only {n} overlapping non-missing months between predictor and target.")

    xc = x - x.mean()
    yc = y - y.mean()
    sxx = np.sum(xc**2)
    slope = np.sum(xc * yc) / sxx
    intercept = y.mean() - slope * x.mean()
    resid = yc - slope * xc
    dof = n - 2
    s2 = np.sum(resid**2) / dof if dof > 0 else np.nan
    se_slope = np.sqrt(s2 / sxx) if s2 > 0 else 0.0
    tval = slope / se_slope if se_slope > 0 else np.inf
    pval = 2 * stats.t.sf(np.abs(tval), dof) if dof > 0 else np.nan
    r = float(np.corrcoef(x, y)[0, 1])
    return {"slope": slope, "intercept": intercept, "r": r, "r2": r**2, "pvalue": pval, "n": n}


def build_implied_cumulative(
    pc_series: pd.Series,
    original_tendency: pd.Series,
    fit: dict,
) -> tuple[pd.Series, pd.Series]:
    """Reconstruct two directly comparable cumulative time series, both
    zeroed at t=0 (their first common, non-missing month):

      - 'actual': running cumulative sum of the real, undetrended WWV
        tendency itself -- re-integrating the observed tendency back into
        an anomaly-like trajectory (up to the additive constant fixed by
        the t=0 zeroing).
      - 'implied': running cumulative sum of the tendency IMPLIED by the
        SST pattern's projection time series -- slope*PC(t) ONLY, using
        the slope from `fit` (the same regress_timeseries(pc_series,
        original_tendency) result used for r^2). `fit["intercept"]`, if
        present, is deliberately ignored here. Since that regression is
        in the real tendency's own units (km^3/month), this is directly
        comparable to 'actual'.

    Both series are cumulative sums over their common index (a handful of
    interior missing months, if any, are treated as "no accumulated
    change" that month rather than breaking the running sum). Comparing
    the two shows how much of the real WWV variability -- including its
    long-term trend, since both curves accumulate that too, but especially
    the shorter-term wiggles riding on top of it -- the diagnosed SST
    pattern's projection can reconstruct on its own.

    WHY THE INTERCEPT IS EXCLUDED (TREND-BY-CONSTRUCTION CAVEAT):
    `fit["intercept"]` (from regress_timeseries()) equals
    `mean(original_tendency) - slope*mean(pc_series)` exactly. Whenever
    `pc_series` is z-scored (mean ~0 over the fit sample) -- true of every
    predictor fed through here in this pipeline (PC(t), the solar index,
    ...) -- `intercept` is therefore ~= mean(original_tendency),
    REGARDLESS of the predictor's real explanatory power. Cumulatively
    summing that near-constant intercept over a long record produces a
    straight-line trend matching the real tendency's own long-term mean,
    even for a predictor with essentially zero genuine skill (verified
    numerically: an unrelated synthetic predictor with r^2=0.05% still
    produced an intercept-included cumulative trend of comparable
    magnitude to the actual one). So a shared long-term trend between
    'actual' and an intercept-included curve is NOT by itself evidence the
    predictor is real -- it's close to guaranteed by construction. Using
    ONLY the slope*pc term means any resemblance between 'actual' and
    'implied' -- including any residual trend -- has to come from the
    predictor's own (post-detrending, if applicable) structure rather than
    being guaranteed.
    """
    common = pc_series.index.intersection(original_tendency.index).sort_values()
    pc = pc_series.reindex(common)
    actual_tendency = original_tendency.reindex(common)
    implied_tendency = fit["slope"] * pc

    actual_cum = actual_tendency.fillna(0.0).cumsum()
    implied_cum = implied_tendency.fillna(0.0).cumsum()

    # Zero both at t=0 (the first common month) per the request, rather
    # than leaving in whatever that first month's own tendency value was.
    actual_cum = actual_cum - actual_cum.iloc[0]
    implied_cum = implied_cum - implied_cum.iloc[0]

    actual_cum.name = "actual_cumulative"
    implied_cum.name = "implied_cumulative"
    return actual_cum, implied_cum


def implied_trend_diagnostic(
    pc_series: pd.Series,
    original_tendency: pd.Series,
    fit: dict,
    n_null: int = 2000,
    seed: int = 321,
    alpha: float = 0.05,
    offset_ratio_max: float = 0.5,
) -> dict:
    """Quantify what the slope-only implied cumulative curve (see
    build_implied_cumulative()) says about the LONG-TERM TREND of WWV, and
    test it against a spectrum-preserving null, so a statement like "the
    SST pattern's cumulative effect strengthens/weakens the long-term WWV
    trend" can be made (or withheld) with a number behind it. Two
    statistics are reported, because they answer different questions and
    only one of them is immune to PC(t)'s arbitrary zero point:

    1. LEVEL TREND (zero-point-DEPENDENT). Over the common non-missing
       months the slope-only implied tendency is slope*PC(t), so the
       straight-line trend of its cumulative sum is, per month, exactly
       implied_trend = slope * mean(PC), versus actual_trend =
       mean(tendency). Because the intercept is excluded this is not forced
       to match -- but it is only as meaningful as mean(PC), the zero
       point of PC(t), which for the modulated pathways is NOT z-scored and
       is set by the SST baseline/detrending, pattern normalization and
       (LOYO) edge extrapolation rather than by anything physical. So the
       level verdict is WITHHELD ("offset-dominated") whenever
       |mean(PC)| > offset_ratio_max * std(PC): there, implied_trend is
       mostly the offset times the slope. (Validated: a PC that is
       causally unrelated to the tendency's mean, merely offset from zero,
       reproduces the actual trend almost exactly -- slope*offset -- and
       would otherwise read as "strengthens".)

    2. DRIFT (zero-point-FREE). The OLS drift of PC(t) over time
       (PC units/decade) times the slope gives how fast the pattern-implied
       tendency itself is changing, in km^3/month per decade (reported
       x12, km^3/yr per decade); the cumulative curve's CURVATURE. It is
       unaffected by any constant added to PC. "drift_effect" says whether
       that drift moves the implied tendency in the SAME direction as the
       actual long-term trend ("strengthens over time") or the opposite
       ("weakens over time"), when significant.

    NULL (both). `pc_series` is phase-randomized (Fourier surrogate, same
    construction as _phase_randomize_1d(): exact power spectrum and mean
    preserved, phases scrambled) `n_null` times; each surrogate is
    regressed against the real tendency (its own slope_s) and its implied
    trend slope_s*mean(PC) and implied drift slope_s*drift_s recorded.
    Spectrum-preserving surrogates of red series drift spuriously, so the
    drift null properly accounts for that. Two-sided p = (1 + #{|null| >=
    |observed|}) / (1 + n_null).

    CAVEAT FOR IN-SAMPLE PCs: an in-sample PC(t) was built from a pattern
    diagnosed against this same tendency, so its slope is optimistic and
    these p-values inherit that (the pattern-search circularity the main
    script's divergence test exists for). Trust the LOYO PC; treat the
    in-sample row as informational. Months where `pc_series` has interior
    NaNs are dropped (series compressed) before phase randomization --
    harmless for the LOYO series' contiguous WWV-era block.

    Returns a dict of all quantities plus "verdict" (level: "strengthens"/
    "weakens"/"indeterminate"/"offset-dominated") and "drift_effect".
    """
    common = pc_series.index.intersection(original_tendency.index).sort_values()
    x = pc_series.reindex(common).to_numpy(dtype=float)
    y = original_tendency.reindex(common).to_numpy(dtype=float)
    valid = ~np.isnan(x) & ~np.isnan(y)
    x, y, dates = x[valid], y[valid], common[valid]
    n = len(x)
    keys = ("pc_mean", "pc_std", "slope", "implied_trend_per_yr", "actual_trend_per_yr",
            "fraction_of_actual", "null_lo_per_yr", "null_hi_per_yr", "pvalue",
            "pc_drift_per_decade", "implied_drift_per_yr_per_decade",
            "actual_drift_per_yr_per_decade", "drift_null_lo", "drift_null_hi", "drift_pvalue",
            "slope_full", "r_band")
    out = {"n": n, "slope_basis": fit.get("slope_basis", "full series")}
    if n < 10:
        out.update({k: np.nan for k in keys})
        out["verdict"] = "indeterminate"
        out["drift_effect"] = "indeterminate"
        return out

    pc_mean, pc_std = float(x.mean()), float(x.std())
    slope = float(fit["slope"])
    implied = slope * pc_mean
    actual = float(y.mean())

    # Time axis in decades (calendar-based, so interior gaps are respected).
    tdec = ((dates.year.to_numpy() - dates.year.to_numpy()[0])
            + (dates.month.to_numpy() - 1) / 12.0) / 10.0
    tc = tdec - tdec.mean()
    stt = float(np.sum(tc ** 2))
    pc_drift = float(np.sum(tc * (x - pc_mean)) / stt)
    implied_drift = slope * pc_drift
    actual_drift = float(np.sum(tc * (y - actual)) / stt)

    yc = y - actual
    rng = np.random.default_rng(seed)
    null_trend = np.empty(n_null)
    null_drift = np.empty(n_null)

    # If the scaling slope was estimated on a band-passed pair (fit["slope_band_years"],
    # see SLOPE_FIT_BAND_YEARS), every surrogate's own slope must be estimated the
    # same way, or the null would describe a different statistic than the observed
    # one. Surrogates are placed back on the regular month grid at the valid months.
    band = fit.get("slope_band_years")
    gpos = None
    if band is not None:
        grid = pd.date_range(dates[0], dates[-1], freq="MS")
        gpos = grid.get_indexer(dates)
        if np.any(gpos < 0):
            band = None  # off-grid timestamps: cannot place on the monthly grid; fall back
        else:
            y_grid = np.full(len(grid), np.nan)
            y_grid[gpos] = y
            yb = bandpass_nan(y_grid, band)
            ok_b = np.isfinite(yb)
            ybc = yb[ok_b] - yb[ok_b].mean()
            sbb = float(np.sum(ybc ** 2))
    for i in range(n_null):
        xs = _phase_randomize_1d(x, rng)
        xsc = xs - xs.mean()
        if band is not None:
            x_grid = np.full(len(grid), np.nan)
            x_grid[gpos] = xs
            xb = bandpass_nan(x_grid, band)[ok_b]
            xbc = xb - xb.mean()
            denom_b = np.sum(xbc ** 2)
            slope_s = np.sum(xbc * ybc) / denom_b if denom_b > 0 else 0.0
        else:
            denom = np.sum(xsc ** 2)
            slope_s = np.sum(xsc * yc) / denom if denom > 0 else 0.0
        null_trend[i] = slope_s * pc_mean
        null_drift[i] = slope_s * float(np.sum(tc * xsc) / stt)
    p = (1 + np.sum(np.abs(null_trend) >= abs(implied))) / (1 + n_null)
    p_drift = (1 + np.sum(np.abs(null_drift) >= abs(implied_drift))) / (1 + n_null)

    if pc_std > 0 and abs(pc_mean) <= 1e-9 * pc_std:
        # PC(t) is zero-mean to rounding (e.g. an in-sample static-pattern PC built from
        # a centered predictor): the implied level trend is numerically 0 and the
        # phase-randomization null (which preserves the mean) is 0 too, so comparing
        # them is meaningless -- never report "strengthens"/"weakens" from it.
        verdict = "indeterminate"
    elif pc_std > 0 and abs(pc_mean) > offset_ratio_max * pc_std:
        verdict = "offset-dominated"
    elif p < alpha and actual != 0 and implied != 0:
        verdict = "strengthens" if np.sign(implied) == np.sign(actual) else "weakens"
    else:
        verdict = "indeterminate"
    if p_drift < alpha and actual != 0 and implied_drift != 0:
        drift_effect = ("strengthens over time" if np.sign(implied_drift) == np.sign(actual)
                        else "weakens over time")
    else:
        drift_effect = "indeterminate"

    out.update({
        "pc_mean": pc_mean, "pc_std": pc_std, "slope": slope,
        "implied_trend_per_yr": implied * 12.0,
        "actual_trend_per_yr": actual * 12.0,
        "fraction_of_actual": implied / actual if actual != 0 else np.nan,
        "null_lo_per_yr": float(np.percentile(null_trend, 100 * alpha / 2)) * 12.0,
        "null_hi_per_yr": float(np.percentile(null_trend, 100 * (1 - alpha / 2))) * 12.0,
        "pvalue": float(p), "verdict": verdict,
        "pc_drift_per_decade": pc_drift,
        "implied_drift_per_yr_per_decade": implied_drift * 12.0,
        "actual_drift_per_yr_per_decade": actual_drift * 12.0,
        "drift_null_lo": float(np.percentile(null_drift, 100 * alpha / 2)) * 12.0,
        "drift_null_hi": float(np.percentile(null_drift, 100 * (1 - alpha / 2))) * 12.0,
        "drift_pvalue": float(p_drift), "drift_effect": drift_effect,
        "slope_full": float(fit.get("slope_full", slope)),
        "r_band": float(fit.get("r_band", np.nan)),
    })
    return out


def _slope_basis_note(d: dict) -> str:
    """' (scaled on 2-10 yr band, r_band=+0.61; full-series slope would be +0.40, ratio 0.67)'
    when the scaling slope was estimated on a band-passed pair; '' otherwise."""
    basis = d.get("slope_basis", "full series")
    if basis == "full series" or not np.isfinite(d.get("slope_full", np.nan)):
        return ""
    ratio = d["slope"] / d["slope_full"] if d["slope_full"] != 0 else np.nan
    return (f" (scaled on {basis}, r_band={d['r_band']:+.2f}; full-series slope would be "
            f"{d['slope_full']:+.3g}, band/full = {ratio:.2f})")


def format_implied_trend_diagnostic(label: str, d: dict) -> str:
    """Console summary of implied_trend_diagnostic()'s result."""
    if not np.isfinite(d.get("implied_trend_per_yr", np.nan)):
        return f"    [trend diagnostic] {label}: too few valid months ({d['n']})."
    level_note = ""
    if abs(d["pc_mean"]) <= 1e-9 * d["pc_std"]:
        level_note = (" (PC is zero-mean to rounding, so the implied LEVEL trend is 0 by "
                      "construction -- use the drift line)")
    elif d["verdict"] == "offset-dominated":
        level_note = (" (level verdict withheld: |mean(PC)| > 0.5*std(PC), so the implied "
                      "level trend is mostly PC's arbitrary offset -- use the drift line)")
    return (
        f"    [trend diagnostic] {label} (n={d['n']}):\n"
        f"        mean(PC)={d['pc_mean']:+.3g}, std(PC)={d['pc_std']:.3g}, "
        f"slope={d['slope']:+.3g} km^3/month per PC unit{_slope_basis_note(d)}\n"
        f"        LEVEL: implied trend = slope*mean(PC)*12 = {d['implied_trend_per_yr']:+.3g} km^3/yr   "
        f"actual = {d['actual_trend_per_yr']:+.3g} km^3/yr   (implied/actual = {d['fraction_of_actual']:+.2f})\n"
        f"               null 95% [{d['null_lo_per_yr']:+.3g}, {d['null_hi_per_yr']:+.3g}], "
        f"p={d['pvalue']:.3f} => {d['verdict'].upper()}{level_note}\n"
        f"        DRIFT: implied tendency drift = {d['implied_drift_per_yr_per_decade']:+.3g} km^3/yr per decade   "
        f"actual = {d['actual_drift_per_yr_per_decade']:+.3g}\n"
        f"               null 95% [{d['drift_null_lo']:+.3g}, {d['drift_null_hi']:+.3g}], "
        f"p={d['drift_pvalue']:.3f} => {d['drift_effect'].upper()}"
    )


# --------------------------------------------------------------------------
# Curve-similarity significance test (see module docstring)
# --------------------------------------------------------------------------


def _phase_randomize_1d(x: np.ndarray, rng: np.random.Generator) -> np.ndarray:
    """Fourier-transform (FT) surrogate of the real 1D series `x`: preserves
    its exact power spectrum (variance, autocorrelation/"redness") while
    replacing every frequency's phase with an independent, uniformly random
    draw, destroying any specific timing relationship it has to anything
    else. Standard method (Theiler et al. 1992), and the same construction
    described in Roundy (2026, MDPI Forecasting 14(9):186) -- see the module
    docstring's CURVE-SIMILARITY SIGNIFICANCE TEST section.

    Uses numpy's real FFT (rfft/irfft) rather than manually mirroring the
    negative-frequency half of a full complex FFT: rfft only ever computes
    the non-negative frequencies, and irfft reconstructs the correct
    Hermitian-symmetric spectrum automatically, so the result is guaranteed
    real (to floating-point precision) without any manual conjugate-
    reflection bookkeeping. The DC term (index 0) is left completely
    untouched (its phase carries the series' sign/mean information, and
    randomizing it would shift the surrogate's mean away from the
    original's); for even-length `x`, the Nyquist term (the last rfft bin)
    is also left untouched, since it must be purely real for a real-valued
    inverse transform and has no companion frequency to pair with.
    """
    n = len(x)
    fft_vals = np.fft.rfft(x)
    amp = np.abs(fft_vals)
    phases = rng.uniform(0.0, 2.0 * np.pi, size=len(fft_vals))
    randomized = amp * np.exp(1j * phases)
    randomized[0] = fft_vals[0]        # preserve the series mean exactly
    if n % 2 == 0:
        randomized[-1] = fft_vals[-1]  # Nyquist bin must stay real
    return np.fft.irfft(randomized, n=n)


def bootstrap_phase_randomization_divergence(
    predictor_std: pd.Series,
    tendency_detrended: pd.Series,
    pc_series: pd.Series,
    pc_tropical_series: pd.Series,
    original_tendency: pd.Series,
    fit: dict,
    fit_tropical: dict,
    sst_diagnosis_2d: np.ndarray,
    sst_projection_2d: np.ndarray,
    sst_time: pd.DatetimeIndex,
    tropical_mask: np.ndarray,
    n_bootstrap: int = DIVERGENCE_N_BOOTSTRAP,
    seed: int = DIVERGENCE_SEED,
    progress_every: int = 0,
    progress_label: str = "",
) -> dict:
    """Curve-similarity significance test (see the module docstring's
    CURVE-SIMILARITY SIGNIFICANCE TEST section): tests the null hypothesis
    that there is NO real relationship between the diagnosed SST pattern
    and actual WWV behavior, by seeing how often an index with no genuine
    connection to WWV -- but the same power spectrum as the real detrended
    WWV predictor -- can, via this same diagnose-project-regress pipeline,
    be pattern-matched against the real SST field and still reconstruct a
    WWV-tendency-like curve about as well as the real analysis reconstructs
    the actual one.

    IMPORTANT DESIGN NOTE -- what the null draws are validated against, and
    why: the most literal reading of "no relationship" would hold
    `original_tendency` (the real, undetrended WWV tendency) fixed as the
    validation target for every draw, changing only the diagnosis
    predictor. That was tried first and rejected: `original_tendency` and
    the (detrended) diagnosis predictor are nearly the same series (their
    difference is only the smooth, low-order trend removed by
    detrend_linear_quadratic() -- see `trend_only` below), so validating
    against the fixed real target lets a draw's diagnosed-and-reprojected
    pattern partially reconstruct *itself* regardless of true SST content
    (a "self-referential overfitting" artifact of the regress-then-project
    pipeline: regression_map() builds a pattern FROM a time series, then
    project_onto_pattern() reads that same pattern back out of the SAME SST
    field, which mechanically correlates the result with whatever built the
    pattern). Calibration testing against known-unrelated synthetic data
    confirmed this: it rejected the null far more often than the nominal
    false-positive rate, even with SST replaced by pure white noise.

    Instead, each draw is validated against its OWN synthetic "reality":
    the phase-randomized surrogate (rescaled back to `tendency_detrended`'s
    real physical units and mean) plus the SAME real, deterministic trend
    component that detrending removed from the real predictor
    (`trend_only = original_tendency - tendency_detrended`). This mirrors
    the real analysis's own structure exactly -- diagnose against a
    detrended series, then validate against that series' undetrended
    counterpart -- so a draw's null "skill" reflects only the same generic,
    self-referential circularity the real analysis is also subject to, not
    an inflated version of it. Rescaling the surrogate back to physical
    units (rather than leaving it standardized) matters here: the relative
    weight of the random part versus the shared deterministic trend in the
    validation target has to match the real analysis's own ratio, or the
    null is testing a different-shaped problem.

    `predictor_std` is the real detrended, standardized WWV tendency (step
    1's predictor) that gets phase-randomized (only its shape/timing is
    used; being standardized makes no difference to the diagnosed pattern
    or final skill, since project_onto_pattern()'s normalization and
    regress_timeseries()'s slope both automatically absorb any constant
    rescaling of the diagnosis predictor). `tendency_detrended` is the same
    predictor BEFORE standardization, in `original_tendency`'s own physical
    units -- used only to rescale each surrogate back to realistic units
    and to compute `trend_only`. `pc_series`/`fit` and
    `pc_tropical_series`/`fit_tropical` are the already-computed real
    global and tropical-restricted PC(t) series and their
    regress_timeseries() fits against `original_tendency` (used only for
    the REAL analysis's own divergence trajectory -- `original_tendency`
    itself is never used as a null draw's validation target). `sst_diagnosis_2d`
    is the SST field step 1's regression_map() is run against for every
    draw (the real, unfiltered field, unchanged); `sst_projection_2d` is
    the field step 2 projects onto -- in THIS script, the further-detrended
    field (see detrend_linear_quadratic_2d() and the MATCHED-PERIOD
    DETRENDING VARIANT section above), unlike ersst_wwv_regression.py where
    the two are identical; this function's shared signature (with
    `sst_diagnosis_2d` and `sst_projection_2d` passed separately) is exactly
    what lets both scripts share one implementation.
    `tropical_mask` restricts the tropical-domain projection exactly like
    `restrict_mask` elsewhere in this module.

    For each of `n_bootstrap` draws:
      1. Build a phase-randomized surrogate of `predictor_std`
         (_phase_randomize_1d()) -- same power spectrum, randomized timing.
      2. Regress the REAL `sst_diagnosis_2d` field against this surrogate
         (regression_map()) to get a (typically weak, spurious) null
         pattern -- full re-diagnosis, not a reuse of the real pattern.
      3. Project the REAL `sst_projection_2d` field onto that null pattern,
         once globally and once with `tropical_mask` applied, to get
         PC_null(t) for each domain -- reusing the same diagnosed pattern
         for both, since step 1 doesn't depend on the projection domain.
      4. Rescale the surrogate to `tendency_detrended`'s physical units/mean
         and add back `trend_only`, giving this draw's own synthetic
         validation target; regress that (never the fixed real
         `original_tendency`) onto each domain's PC_null(t), and compute
         the resulting null residual's cumulative-sum divergence trajectory
         (see build_implied_cumulative()'s "actual minus implied"
         convention) and its demeaned max(|cumulative sum|) test statistic,
         for exactly the same reason (and by exactly the same computation)
         as the real analysis's own divergence statistic below.

    Returns a dict with "global" and "tropical" sub-dicts, each shaped:
      - "common_index": the DatetimeIndex the divergence series lines up
        with (same convention as build_implied_cumulative()).
      - "divergence_actual": pd.Series, the real actual_cum - implied_cum
        gap, zeroed at t=0 -- what's drawn on the plot, original scale.
      - "divergence_null": (n_bootstrap, n_common) array of null divergence
        trajectories in the SAME real physical units -- what the plotted
        band is built from.
      - "max_abs_divergence_actual" / "max_abs_divergence_null": the actual
        test statistic, computed on DEMEANED residuals (see below).
      - "p_value": one-sided, add-one-smoothed empirical p-value -- the
        fraction of null test-statistic values at or below the real one.
        SMALL means the real curves are more similar than a spuriously-
        diagnosed, unrelated index typically manages (genuine relationship,
        null of "no relationship" rejected); LARGE means an unrelated index
        of the same spectral character often fits about this well by
        chance (not distinguishable from noise).
      - "n_bootstrap": echoed back for bookkeeping.

    Both domains share the same `n_bootstrap` surrogate draws and the same
    (expensive) regression_map() call per draw -- only the projection mask
    differs -- so this costs about HALF of running the two domains through
    separate calls, and roughly the same order as RUN_BOOTSTRAP_TEST's own
    SST-year bootstrap per draw.

    Demeaning note: the test statistic uses demeaned residuals (both real
    and null) for the same reason established when this test used block-
    permutation -- a residual sequence that runs mostly one sign for a
    sustained stretch has a raw cumulative sum that's nearly monotonic
    regardless of ordering, which would make a raw-cumsum statistic almost
    blind to clustering. Here this matters less in practice than it did
    before: an intercept-including OLS fit already has (very close to)
    exactly zero-mean residuals over its own fitted sample by construction,
    so demeaning is a cheap consistency/safety measure, not the load-
    bearing correction it was for the old block-permutation test.
    """
    def _real_divergence(pc: pd.Series, fit_: dict):
        common = pc.index.intersection(original_tendency.index).sort_values()
        pc_c = pc.reindex(common)
        actual = original_tendency.reindex(common)
        implied = fit_["intercept"] + fit_["slope"] * pc_c
        resid = (actual.fillna(0.0) - implied.fillna(0.0)).to_numpy(dtype=float)
        d_raw = np.cumsum(resid)
        d_raw = d_raw - d_raw[0]
        demeaned = resid - resid.mean()
        d_demeaned = np.cumsum(demeaned)
        d_demeaned = d_demeaned - d_demeaned[0]
        return common, d_raw, float(np.max(np.abs(d_demeaned)))

    common_g, d_actual_g, max_abs_actual_g = _real_divergence(pc_series, fit)
    common_t, d_actual_t, max_abs_actual_t = _real_divergence(pc_tropical_series, fit_tropical)

    z_vals = predictor_std.to_numpy(dtype=float)
    z_time = predictor_std.index

    # Physical-unit rescaling for each surrogate, and the shared real trend
    # component added back to reconstruct each draw's own synthetic
    # "reality" -- see the DESIGN NOTE above.
    sigma = float(tendency_detrended.std())
    mu = float(tendency_detrended.mean())
    common_trend = tendency_detrended.index.intersection(original_tendency.index)
    trend_only = (
        original_tendency.reindex(common_trend) - tendency_detrended.reindex(common_trend)
    ).dropna()

    rng = np.random.default_rng(seed)
    d_null_g = np.empty((n_bootstrap, len(common_g)))
    d_null_t = np.empty((n_bootstrap, len(common_t)))
    max_abs_null_g = np.empty(n_bootstrap)
    max_abs_null_t = np.empty(n_bootstrap)

    for i in range(n_bootstrap):
        z_i = _phase_randomize_1d(z_vals, rng)
        z_i_series = pd.Series(z_i, index=z_time)

        # Step 1 (re-diagnosis): a typically weak/spurious pattern from an
        # index with no real relationship to WWV, against the REAL SST
        # field -- "what would happen if SST and WWV tendency were only
        # randomly related." (Standardization doesn't matter here -- see
        # the docstring.)
        slope_i, _, _, _ = regression_map(z_i_series, sst_diagnosis_2d, sst_time)

        # This draw's own synthetic "reality": the surrogate rescaled to
        # tendency_detrended's real units/mean, plus the same real trend
        # component the real predictor had removed -- see the DESIGN NOTE
        # above for why this (not the fixed real original_tendency) is
        # what each draw is validated against.
        z_i_physical = pd.Series(z_i * sigma + mu, index=z_time)
        null_target_i = z_i_physical.add(trend_only, fill_value=0.0)

        for mask, common, d_null, max_abs_null in (
            (None, common_g, d_null_g, max_abs_null_g),
            (tropical_mask, common_t, d_null_t, max_abs_null_t),
        ):
            # Step 2: project the REAL SST field onto the noise-diagnosed pattern.
            pc_i = project_onto_pattern(slope_i, sst_projection_2d, restrict_mask=mask)
            pc_i_series = pd.Series(pc_i, index=sst_time)

            # Steps 3-4: regress this draw's OWN synthetic target (never
            # the fixed real original_tendency) onto this null PC(t).
            fit_i = regress_timeseries(pc_i_series, null_target_i)
            pc_i_c = pc_i_series.reindex(common)
            target_c = null_target_i.reindex(common)
            implied_i = fit_i["intercept"] + fit_i["slope"] * pc_i_c
            resid_i = (target_c.fillna(0.0) - implied_i.fillna(0.0)).to_numpy(dtype=float)

            d_raw = np.cumsum(resid_i)
            d_raw = d_raw - d_raw[0]
            d_null[i] = d_raw

            demeaned_i = resid_i - resid_i.mean()
            d_demeaned = np.cumsum(demeaned_i)
            d_demeaned = d_demeaned - d_demeaned[0]
            max_abs_null[i] = np.max(np.abs(d_demeaned))

        if progress_every and (i + 1) % progress_every == 0:
            label = f"{progress_label}: " if progress_label else ""
            print(f"    {label}{i + 1}/{n_bootstrap} phase-randomization draws")

    p_value_g = (1 + int(np.sum(max_abs_null_g <= max_abs_actual_g))) / (1 + n_bootstrap)
    p_value_t = (1 + int(np.sum(max_abs_null_t <= max_abs_actual_t))) / (1 + n_bootstrap)

    return {
        "global": {
            "common_index": common_g,
            "divergence_actual": pd.Series(d_actual_g, index=common_g, name="divergence"),
            "divergence_null": d_null_g,
            "max_abs_divergence_actual": max_abs_actual_g,
            "max_abs_divergence_null": max_abs_null_g,
            "p_value": p_value_g,
            "n_bootstrap": n_bootstrap,
        },
        "tropical": {
            "common_index": common_t,
            "divergence_actual": pd.Series(d_actual_t, index=common_t, name="divergence"),
            "divergence_null": d_null_t,
            "max_abs_divergence_actual": max_abs_actual_t,
            "max_abs_divergence_null": max_abs_null_t,
            "p_value": p_value_t,
            "n_bootstrap": n_bootstrap,
        },
    }


def summarize_divergence(result: dict) -> dict:
    """Condense one domain's bootstrap_phase_randomization_divergence()
    sub-result into the handful of numbers worth a CSV row / print
    statement -- mirrors summarize_bootstrap()'s role for the (separate)
    SST-based test. Pass result["global"] or result["tropical"]."""
    return {
        "p_value": result["p_value"],
        "max_abs_divergence_actual": result["max_abs_divergence_actual"],
        "max_abs_divergence_null_95pct": float(np.percentile(result["max_abs_divergence_null"], 95)),
        "n_bootstrap": result["n_bootstrap"],
    }


# --------------------------------------------------------------------------
# ENSO/PDO comparison (see module docstring)
# --------------------------------------------------------------------------


def compare_pc_to_climate_indices(
    pc_series: pd.Series,
    indices: dict[str, pd.Series],
    max_lag_months: int = INDEX_COMPARISON_MAX_LAG_MONTHS,
) -> pd.DataFrame:
    """Correlate `pc_series` against each reference series in `indices`
    (e.g. {"ONI": oni_series, "PDO": pdo_series}) at every monthly lag from
    -max_lag_months to +max_lag_months (see the module docstring's ENSO/PDO
    COMPARISON section).

    Positive `lag_months` means the REFERENCE INDEX leads pc_series by that
    many months -- i.e. it answers "does the index `lag_months` months ago
    predict pc_series today," the physically relevant direction for testing
    a delayed/integrated oceanic response (PDO lagging ENSO forcing).
    Negative lag means pc_series leads the index instead.

    Returns a long-format DataFrame with one row per (index name, lag):
    columns 'index', 'lag_months', 'r', 'pvalue', 'n'. Lags with fewer than
    24 overlapping non-missing months are skipped (too few to trust a
    correlation). A zero-row DataFrame with the right columns is returned
    if `indices` is empty or every lag came up short.
    """
    rows = []
    for name, idx_series in indices.items():
        for lag in range(-max_lag_months, max_lag_months + 1):
            # Shifting the reference index's own timestamps forward by
            # `lag` months, then aligning to a common calendar time T,
            # compares idx(T - lag) to pc(T) -- i.e. the index `lag`
            # months earlier versus pc_series now, matching the "positive
            # lag = index leads" convention documented above.
            shifted = idx_series.copy()
            shifted.index = shifted.index + pd.DateOffset(months=lag)
            common = pc_series.index.intersection(shifted.index)
            x = shifted.reindex(common).to_numpy(dtype=float)
            y = pc_series.reindex(common).to_numpy(dtype=float)
            valid = ~np.isnan(x) & ~np.isnan(y)
            x, y = x[valid], y[valid]
            n = len(x)
            if n < 24:
                continue
            r = float(np.corrcoef(x, y)[0, 1])
            dof = n - 2
            with np.errstate(invalid="ignore", divide="ignore"):
                tval = r * np.sqrt(dof / max(1e-12, (1 - r**2)))
            pval = 2 * stats.t.sf(np.abs(tval), dof) if dof > 0 else np.nan
            rows.append({"index": name, "lag_months": lag, "r": r, "pvalue": pval, "n": n})
    return pd.DataFrame(rows, columns=["index", "lag_months", "r", "pvalue", "n"])


# --------------------------------------------------------------------------
# Bootstrap significance test (see module docstring)
# --------------------------------------------------------------------------


def _complete_year_positions(
    time_index: pd.DatetimeIndex,
) -> tuple[dict[int, np.ndarray], list[int], np.ndarray]:
    """Group `time_index`'s integer row positions by calendar year. Returns
    (year_to_positions, complete_years, incomplete_positions):
      - year_to_positions: every year's row positions (chronological, since
        `time_index` is monotonic), complete or not.
      - complete_years: sorted years with all 12 months present -- the pool
        eligible for whole-year block resampling.
      - incomplete_positions: row positions belonging to any partial year
        (e.g. the record's first or last calendar year, if it starts/ends
        mid-year) -- too short to swap for a whole year, so the bootstrap
        leaves them untouched.
    """
    years = time_index.year.to_numpy()
    year_to_positions: dict[int, np.ndarray] = {
        int(y): np.nonzero(years == y)[0] for y in np.unique(years)
    }
    complete_years = sorted(y for y, pos in year_to_positions.items() if len(pos) == 12)
    complete_set = set(complete_years)
    incomplete_chunks = [pos for y, pos in year_to_positions.items() if y not in complete_set]
    incomplete_positions = np.concatenate(incomplete_chunks) if incomplete_chunks else np.array([], dtype=int)
    return year_to_positions, complete_years, incomplete_positions


def _year_block_bootstrap_sst_multi(
    fields: list[np.ndarray],
    year_to_positions: dict[int, np.ndarray],
    complete_years: list[int],
    rng: np.random.Generator,
) -> list[np.ndarray]:
    """Build one Monte Carlo surrogate draw for the null hypothesis "no
    genuine SST-WWV relationship", applied SIMULTANEOUSLY to every field in
    `fields` (here: the original 'unfiltered' field used to diagnose the
    null pattern, step 1, and the further-detrended field used to project
    it, step 2 -- see the module docstring's MATCHED-PERIOD DETRENDING
    VARIANT section): a single resampling of complete calendar years WITH
    replacement (a standard annual block bootstrap) is drawn ONCE and then
    applied identically to each field in turn, so every draw uses the SAME
    reshuffled years across all of them -- keeping them a physically
    consistent pair (or more) of surrogate fields, exactly as the real,
    non-bootstrapped analysis's diagnosis and projection fields are matched.
    Preserves each grid cell's own within-year persistence/spatial
    coherence while scrambling which year's SST lines up with which year of
    the real WWV record. Starting from a full copy of each real field means
    any leftover partial year at the record's start/end (see
    _complete_year_positions) is left untouched for free, since only
    `complete_years`' positions get overwritten below.

    Returns a list of surrogate fields, same length/shapes/order as
    `fields`.
    """
    sampled_source_years = rng.choice(complete_years, size=len(complete_years), replace=True)
    boosted = [np.array(field, copy=True) for field in fields]
    for target_year, source_year in zip(complete_years, sampled_source_years):
        target_pos = year_to_positions[target_year]
        source_pos = year_to_positions[int(source_year)]
        for orig_field, boot_field in zip(fields, boosted):
            boot_field[target_pos, :] = orig_field[source_pos, :]
    return boosted


def run_bootstrap_significance(
    predictor_std_by_threshold: dict[int, pd.Series],
    original_tendency_by_threshold: dict[int, pd.Series],
    sst_diag_2d: np.ndarray,
    sst_proj_2d: np.ndarray,
    sst_time: pd.DatetimeIndex,
    tropical_mask_flat: np.ndarray,
    n_bootstrap: int = N_BOOTSTRAP,
    seed: int = BOOTSTRAP_SEED,
    progress_every: int | None = None,
    progress_label: str = "",
) -> dict[int, dict]:
    """Year-block bootstrap null test (see the module docstring's BOOTSTRAP
    SIGNIFICANCE TEST and MATCHED-PERIOD DETRENDING VARIANT sections) for
    every threshold in one region at once, sharing the same `n_bootstrap`
    surrogate SST draws across all of them (cheaper, and makes the
    thresholds' null distributions directly comparable draw-for-draw) --
    each threshold still gets its own null pattern every draw, since step
    1's regression uses that threshold's own detrended predictor.

    Unlike the original ersst_wwv_regression.py, this takes TWO SST fields:
    `sst_diag_2d` (the original 'unfiltered' field, used exactly like step
    1's real-analysis field to diagnose each draw's null pattern) and
    `sst_proj_2d` (the further-detrended field, used exactly like step 2's
    real-analysis field to project that null pattern into a null PC(t)).
    Every draw resamples the SAME year sequence from both
    (_year_block_bootstrap_sst_multi()) so they stay a consistent pair, just
    as in the real analysis.

    `predictor_std_by_threshold` / `original_tendency_by_threshold` are
    {threshold: Series} using the SAME series main() already built for the
    real pass (the step-1 standardized detrended predictor, and the real
    undetrended tendency used in steps 3-4) -- nothing here is recomputed
    differently from the real analysis, only re-run against scrambled SST.

    Prints a status line every `progress_every` draws (default: spaced so
    there are about BOOTSTRAP_PROGRESS_UPDATES of them total, regardless of
    `n_bootstrap`) with elapsed time and a rough ETA, so a 1000-draw run
    doesn't sit silent for tens of minutes; `progress_label` (e.g. the
    region code) is prefixed so it's clear which region a multi-region run
    is currently on. Pass progress_every=0 to disable.

    Returns {threshold: {"r2_null_global", "r2_null_tropical": (n_bootstrap,)
    arrays; "implied_cum_null_global", "implied_cum_null_tropical":
    (n_bootstrap, n_common_time) arrays; "common_index": the DatetimeIndex
    those columns line up with}}.
    """
    if progress_every is None:
        progress_every = max(1, n_bootstrap // BOOTSTRAP_PROGRESS_UPDATES)
    prefix = f"    [{progress_label}] " if progress_label else "    "

    rng = np.random.default_rng(seed)
    ocean_mask = ~np.all(np.isnan(sst_diag_2d), axis=0)
    year_to_positions, complete_years, _incomplete_positions = _complete_year_positions(sst_time)
    if len(complete_years) < 10:
        raise ValueError(
            f"Only {len(complete_years)} complete calendar years in the SST record -- "
            "too few for a meaningful year-block bootstrap."
        )

    # Each threshold's alignment against sst_time (which months line up,
    # and the predictor's own mean-centered values) never changes across
    # bootstrap draws -- only the SST *values* at those row positions do --
    # so precompute it once rather than re-deriving it every iteration.
    prep = {}
    for threshold, predictor_std in predictor_std_by_threshold.items():
        common_idx = predictor_std.index.intersection(sst_time)
        pred_aligned = predictor_std.reindex(common_idx).to_numpy(dtype=float)
        time_pos = sst_time.get_indexer(common_idx)
        valid_pred = ~np.isnan(pred_aligned)
        x_full = pred_aligned[valid_pred] - pred_aligned[valid_pred].mean()
        prep[threshold] = {
            "x_full": x_full,
            "idx": time_pos[valid_pred],
            "original_tendency": original_tendency_by_threshold[threshold],
        }

    r2_null_global = {threshold: np.empty(n_bootstrap) for threshold in prep}
    r2_null_tropical = {threshold: np.empty(n_bootstrap) for threshold in prep}
    common_index = {threshold: None for threshold in prep}
    accum_global = {threshold: [] for threshold in prep}
    accum_tropical = {threshold: [] for threshold in prep}

    t_start = time.time()
    for i in range(n_bootstrap):
        if progress_every and (i % progress_every == 0 or i == n_bootstrap - 1):
            elapsed = time.time() - t_start
            done = i + 1
            rate = elapsed / done if done else 0.0
            eta = rate * (n_bootstrap - done)
            print(f"{prefix}bootstrap draw {done}/{n_bootstrap} "
                  f"({100 * done / n_bootstrap:.0f}%) -- elapsed {elapsed:.0f}s, "
                  f"ETA {eta:.0f}s", flush=True)
        sst_diag_boot, sst_proj_boot = _year_block_bootstrap_sst_multi(
            [sst_diag_2d, sst_proj_2d], year_to_positions, complete_years, rng
        )
        y_ocean = sst_diag_boot[:, ocean_mask]

        for threshold, p in prep.items():
            slope_ocean, _, _ = _vectorized_ols_columns(
                p["x_full"], y_ocean[p["idx"], :], compute_pvalue=False
            )
            slope_full = np.full(sst_diag_boot.shape[1], np.nan)
            slope_full[ocean_mask] = slope_ocean

            pc_g_series = pd.Series(project_onto_pattern(slope_full, sst_proj_boot), index=sst_time)
            fit_g = regress_timeseries(pc_g_series, p["original_tendency"])
            r2_null_global[threshold][i] = fit_g["r2"]
            _, implied_g = build_implied_cumulative(pc_g_series, p["original_tendency"], fit_g)

            pc_t_series = pd.Series(
                project_onto_pattern(slope_full, sst_proj_boot, restrict_mask=tropical_mask_flat),
                index=sst_time,
            )
            fit_t = regress_timeseries(pc_t_series, p["original_tendency"])
            r2_null_tropical[threshold][i] = fit_t["r2"]
            _, implied_t = build_implied_cumulative(pc_t_series, p["original_tendency"], fit_t)

            if common_index[threshold] is None:
                common_index[threshold] = implied_g.index
            accum_global[threshold].append(implied_g.reindex(common_index[threshold]).to_numpy())
            accum_tropical[threshold].append(implied_t.reindex(common_index[threshold]).to_numpy())

    return {
        threshold: {
            "r2_null_global": r2_null_global[threshold],
            "r2_null_tropical": r2_null_tropical[threshold],
            "implied_cum_null_global": np.vstack(accum_global[threshold]),
            "implied_cum_null_tropical": np.vstack(accum_tropical[threshold]),
            "common_index": common_index[threshold],
        }
        for threshold in prep
    }


def summarize_bootstrap(r2_actual: float, r2_null: np.ndarray) -> dict:
    """One-sided empirical p-value (add-one smoothed, so it's never exactly
    0 no matter how extreme the real r^2 is relative to n_bootstrap draws)
    for "is r2_actual bigger than chance would produce," plus the null's
    median and 95th-percentile r^2 for context.
    """
    n = len(r2_null)
    p_value = (1 + int(np.sum(r2_null >= r2_actual))) / (1 + n)
    return {
        "p_value": p_value,
        "r2_null_median": float(np.median(r2_null)),
        "r2_null_95pct": float(np.percentile(r2_null, 95)),
        "n_bootstrap": n,
    }


def _bootstrap_cache_key(
    predictor_std_by_threshold: dict[int, pd.Series],
    original_tendency_by_threshold: dict[int, pd.Series],
    n_bootstrap: int,
    seed: int,
) -> str:
    """Hash everything that would change run_bootstrap_significance()'s
    result for a region: N_BOOTSTRAP, the seed, and every threshold's
    step-1 predictor and real tendency data (values AND index, so a
    changed date range or a gap being filled/opened also invalidates the
    cache, not just a value changing). Used to detect a stale on-disk
    bootstrap cache (see BOOTSTRAP_CACHE_DIR) rather than silently reusing
    results computed from different WWV data.
    """
    h = hashlib.sha256()
    h.update(str(n_bootstrap).encode())
    h.update(str(seed).encode())
    for threshold in sorted(predictor_std_by_threshold):
        h.update(str(threshold).encode())
        for series in (predictor_std_by_threshold[threshold], original_tendency_by_threshold[threshold]):
            h.update(series.index.to_numpy().tobytes())
            h.update(series.to_numpy(dtype=float).tobytes())
    return h.hexdigest()


def _bootstrap_cache_path(region_code: str, cache_dir: Path = BOOTSTRAP_CACHE_DIR) -> Path:
    return cache_dir / f"{region_code.lower().replace('-', '_')}.pkl"


def load_bootstrap_cache(
    region_code: str, cache_key: str, cache_dir: Path = BOOTSTRAP_CACHE_DIR
) -> dict[int, dict] | None:
    """Return the cached run_bootstrap_significance() result for this
    region if a cache file exists AND its stored key matches `cache_key`
    (i.e. nothing that would change the result has changed since it was
    written) -- otherwise None, so the caller falls back to recomputing.
    Any read/unpickle failure (corrupt or foreign file) is treated the same
    as "no cache" rather than raising, since this is purely a speed-up.
    """
    cache_path = _bootstrap_cache_path(region_code, cache_dir)
    if not cache_path.exists():
        return None
    try:
        with open(cache_path, "rb") as f:
            cached = pickle.load(f)
        if cached.get("cache_key") != cache_key:
            return None
        return cached["boot_results"]
    except Exception:
        return None


def save_bootstrap_cache(
    region_code: str, cache_key: str, boot_results: dict[int, dict], cache_dir: Path = BOOTSTRAP_CACHE_DIR
) -> Path:
    cache_dir.mkdir(parents=True, exist_ok=True)
    cache_path = _bootstrap_cache_path(region_code, cache_dir)
    with open(cache_path, "wb") as f:
        pickle.dump({"cache_key": cache_key, "boot_results": boot_results}, f)
    return cache_path


# Bumped whenever project_onto_monthly_patterns_loyo()'s result SHAPE
# changes (new/removed dict keys) so an old on-disk cache from before that
# change is detected as stale via the key itself, rather than by luck
# through load_loyo_cache()'s broad except-and-treat-as-a-miss fallback.
# v2 added the pattern-uncertainty band ("pc_global_high"/"_low",
# "pc_tropical_high"/"_low", "pattern_std_by_month").
_LOYO_CACHE_SCHEMA_VERSION = 2


def _loyo_cache_key(
    predictor_std: pd.Series, window_radius: int, buffer_years: int, band_z: float | None = LOYO_BAND_Z
) -> str:
    """Hash everything that would change project_onto_monthly_patterns_
    loyo()'s result for one WWV threshold series: the cache schema
    version, MONTH_WINDOW_RADIUS, LOYO_BUFFER_YEARS, LOYO_BAND_Z,
    TROPICAL_LAT_MIN/MAX (since the same cached run covers both the global
    and tropical projection), and the predictor's own values AND index.
    Same purpose as _bootstrap_cache_key() -- detect a stale on-disk cache
    rather than silently reusing results computed from different WWV data
    or settings.
    """
    h = hashlib.sha256()
    h.update(str(_LOYO_CACHE_SCHEMA_VERSION).encode())
    h.update(str(window_radius).encode())
    h.update(str(buffer_years).encode())
    h.update(str(band_z).encode())
    h.update(str(TROPICAL_LAT_MIN).encode())
    h.update(str(TROPICAL_LAT_MAX).encode())
    h.update(predictor_std.index.to_numpy().tobytes())
    h.update(predictor_std.to_numpy(dtype=float).tobytes())
    return h.hexdigest()


def _loyo_cache_path(region_code: str, threshold: int, cache_dir: Path = LOYO_CACHE_DIR) -> Path:
    return cache_dir / f"{region_code.lower().replace('-', '_')}_thr{threshold}.pkl"


def load_loyo_cache(
    region_code: str, threshold: int, cache_key: str, cache_dir: Path = LOYO_CACHE_DIR
) -> dict | None:
    """Return the cached project_onto_monthly_patterns_loyo() result dict
    for this region/threshold if a cache file exists AND its stored key
    matches `cache_key` -- otherwise None. Any read/unpickle failure
    (corrupt or foreign file, or one from before a schema change --
    caught here as a bonus even though _LOYO_CACHE_SCHEMA_VERSION should
    already have changed the key) is treated the same as "no cache," same
    as load_bootstrap_cache().
    """
    cache_path = _loyo_cache_path(region_code, threshold, cache_dir)
    if not cache_path.exists():
        return None
    try:
        with open(cache_path, "rb") as f:
            cached = pickle.load(f)
        if cached.get("cache_key") != cache_key:
            return None
        return cached["result"]
    except Exception:
        return None


def save_loyo_cache(
    region_code: str, threshold: int, cache_key: str, result: dict, cache_dir: Path = LOYO_CACHE_DIR,
) -> Path:
    cache_dir.mkdir(parents=True, exist_ok=True)
    cache_path = _loyo_cache_path(region_code, threshold, cache_dir)
    with open(cache_path, "wb") as f:
        pickle.dump({"cache_key": cache_key, "result": result}, f)
    return cache_path


# --------------------------------------------------------------------------
# WWV predictor series
# --------------------------------------------------------------------------


def load_wwv_diff_csv(csv_path: Path) -> pd.DataFrame:
    if not csv_path.exists():
        sys.exit(
            f"Couldn't find {csv_path.resolve()}. Run oras5_warm_water_volume.py "
            "and then plot_warm_water_volume.py first -- the latter writes "
            "this file as part of its centered-time-finite-difference step."
        )
    df = pd.read_csv(csv_path, index_col="date", parse_dates=["date"])
    return df.sort_index()


def load_wwv_anomaly_csv(csv_path: Path) -> pd.DataFrame:
    if not csv_path.exists():
        sys.exit(
            f"Couldn't find {csv_path.resolve()}. Run oras5_warm_water_volume.py "
            "and then plot_warm_water_volume.py first -- the latter writes "
            "this file (the plain anomaly, before differencing)."
        )
    df = pd.read_csv(csv_path, index_col="date", parse_dates=["date"])
    return df.sort_index()


def _prettify_region(code: str) -> str:
    import re
    code = re.sub(r"(\d+)([NS])", r"\1°\2", code)
    return code.replace("-", " to ")


# Single source of truth for shortening output filenames: every
# filename-constructing call site in this script and its companion
# scripts (solar_wwv_regression.py, sst_solar_combined_wwv_regression.py,
# era5_wind_mechanism.py) routes through abbreviate_filename() below
# rather than writing full descriptive words directly into a filename.
# Reason: this whole pipeline shares ONE output directory
# (erssttrendfigs), served as a plain web directory listing -- with many
# scripts each producing several filename VARIANTS (global/tropical,
# raw/detrended, in-sample/LOYO, ...) that all start with the same
# long common words ("ersst_cumulative_..."), a directory listing
# truncated to ~20 characters (as most web servers do) shows a long run
# of entries that look IDENTICAL until you click one. Shortening the
# common, repeated words -- not the parts that actually vary between
# files, like region codes and thresholds -- packs the DISTINGUISHING
# information much earlier into each filename.
#
# rename_output_files_to_short_names.py (a separate, standalone script)
# applies this SAME function to files already on disk in an existing
# output directory, so old and newly-generated filenames end up
# identical rather than accumulating two parallel naming schemes.
FILENAME_ABBREVIATIONS: dict[str, str] = {
    "ersst": "es",
    "era5": "e5",
    "wwv": "wv",
    "wind": "wd",
    "solar": "sol",
    "combined": "cmb",
    "cumulative": "cu",
    "reconstruction": "rec",
    "regression": "rg",
    "month": "mo",
    "pattern": "pat",
    "patterns": "pat",
    "trend": "trnd",
    "retained": "ret",
    "index": "idx",
    "indices": "idx",
    "comparison": "cmp",
    "variance": "var",
    "explained": "exp",
    "association": "assc",
    "summary": "sum",
    "significance": "sig",
    "bootstrap": "boot",
    "curve": "cv",
    "similarity": "sim",
    "correlation": "corr",
    "series": "ser",
    "detrended": "det",
    "tropical": "trp",
    "global": "glb",
    "loyocv": "lcv",
    "band": "bnd",
    "consistency": "cons",
    "percent": "pct",
    "modulation": "mod",
    "season": "seas",
    "concentration": "conc",
    "ratio": "rat",
    "climate": "clim",
}


def abbreviate_filename(name: str) -> str:
    """Shorten a filename by replacing long, repeated words with short
    codes from FILENAME_ABBREVIATIONS, leaving anything not in that table
    (region codes like '60s_60n', threshold tags like 'thr10', numbers,
    file extensions) exactly as-is. Splits the filename STEM (everything
    before the last '.') on '_', looks each underscore-separated token up
    case-insensitively, substitutes where there's a match, and rejoins --
    so this is safe to call on any filename this pipeline builds, whether
    or not every token happens to be in the table, and never touches the
    extension.

    Idempotent: abbreviating an already-abbreviated name is a no-op,
    since none of the short codes are themselves dictionary keys -- so
    it's always safe to call this on a name that might already be short
    (e.g. when rename_output_files_to_short_names.py checks whether an
    existing file on disk already has its short name).
    """
    if "." in name:
        stem, _, ext = name.rpartition(".")
        ext = "." + ext
    else:
        stem, ext = name, ""
    parts = stem.split("_")
    short_parts = [FILENAME_ABBREVIATIONS.get(p.lower(), p) for p in parts]
    return "_".join(short_parts) + ext


# Computed once here (rather than each caller re-abbreviating its own
# copy of the literal string) so this module's own write and
# sst_solar_combined_wwv_regression.py's read of the SAME file can never
# drift apart from each other.
PC_SERIES_CSV_NAME = abbreviate_filename("ersst_pc_series.csv")


def _parse_wwv_diff_column(col: str) -> tuple[int, str] | None:
    import re
    m = re.match(r"^WWV_(\d+)C_(.+)_m3_ddt$", col)
    if not m:
        return None
    return int(m.group(1)), m.group(2)


# --------------------------------------------------------------------------
# Plotting
# --------------------------------------------------------------------------


# VOLCANIC-ERUPTION MARKERS (added 2026-10-24 at the user's request). Explosive tropical
# eruptions load the stratosphere with sulfate aerosol and have been linked to a cooler upper
# ocean, reduced warm water volume at the warm end, and possibly El Nino-like responses, but
# El Nino events coincided with El Chichon (1982) and Pinatubo (1991), so the two are hard to
# separate by eye. Every TIME-SERIES figure draws a thin dotted vertical line at each date in
# VOLCANIC_ERUPTIONS that falls inside the panel's own date range (so eruptions before the
# record starts never stretch an axis), labelled with the volcano's name, and adds a legend
# entry. Edit the list freely: (date, name, latitude in degrees N). Dates are the climactic
# (stratosphere-reaching) eruption: El Chichon 4 April 1982 (first major event 28 March),
# Pinatubo 15 June 1991, Hunga Tonga-Hunga Ha'apai 15 January 2022, Agung 17 March 1963,
# Santa Maria 24 October 1902, Krakatau 27 August 1883.
SHOW_VOLCANIC_MARKERS = True
VOLCANIC_ERUPTIONS = (
    ("1883-08-27", "Krakatau", -6.1),
    ("1902-10-24", "Santa Mar\u00eda", 14.8),
    ("1963-03-17", "Agung", -8.3),
    ("1982-04-04", "El Chich\u00f3n", 17.4),
    ("1991-06-15", "Pinatubo", 15.1),
    ("2022-01-15", "Hunga Tonga", -20.5),
)
VOLCANO_COLOR = "#7a4a1c"
VOLCANO_LINESTYLE = (0, (1, 2.2))


def add_volcano_markers(ax, label: bool = True) -> int:
    """Draw a dotted vertical line (and, if `label`, a small rotated name) for every eruption in
    VOLCANIC_ERUPTIONS lying inside the axes' CURRENT x-limits. Call it AFTER the data have been
    plotted on `ax`. Returns the number of markers drawn. No-op if SHOW_VOLCANIC_MARKERS is False."""
    if not SHOW_VOLCANIC_MARKERS:
        return 0
    x0, x1 = ax.get_xlim()
    drawn = 0
    for date, name, _lat in VOLCANIC_ERUPTIONS:
        x = mdates.date2num(pd.Timestamp(date))
        if not (x0 <= x <= x1):
            continue
        ax.axvline(x, color=VOLCANO_COLOR, linewidth=1.3, linestyle=VOLCANO_LINESTYLE, alpha=0.9, zorder=2)
        if label:
            ax.text(x, 0.985, name, transform=ax.get_xaxis_transform(), rotation=90, ha="right", va="top",
                    fontsize=7, color=VOLCANO_COLOR, zorder=6, clip_on=True,
                    bbox=dict(facecolor=CHART_SURFACE, edgecolor="none", alpha=0.75, pad=0.8))
        drawn += 1
    ax.set_xlim(x0, x1)
    return drawn


def volcano_legend_handle():
    """Legend entry matching add_volcano_markers() (append it to a figure legend's handles)."""
    return Line2D([0], [0], color=VOLCANO_COLOR, linewidth=1.3, linestyle=VOLCANO_LINESTYLE,
                  label="Major tropical volcanic eruption")


def plot_region_regression(
    lon: np.ndarray,
    lat: np.ndarray,
    slope_maps: dict[int, np.ndarray],  # {threshold: (ny, nx) slope map}
    pvalue_maps: dict[int, np.ndarray],
    region_code: str,
    output_dir: Path,
    vmax: float,
    skill: dict[int, dict] | None = None,  # {threshold: regress_timeseries() result}
) -> Path:
    """One figure per region: one stacked map per temperature threshold
    found for that region, showing SST anomaly (degC) regressed onto that
    threshold's standardized, DETRENDED WWV-tendency series (step 1),
    hatched where not significant at alpha=%.2f. If `skill` is given, each
    subplot's title is annotated with r^2 and p-value from regressing the
    real, undetrended WWV tendency onto the pattern's projection time
    series (steps 2-4) -- the fraction of real WWV-tendency variance this
    structure actually explains.
    """ % ALPHA
    thresholds = sorted(slope_maps.keys())
    pretty_region = _prettify_region(region_code)

    subplot_kw = {}
    if HAVE_CARTOPY:
        proj = ccrs.PlateCarree(central_longitude=180)
        subplot_kw = {"projection": proj}
        transform = ccrs.PlateCarree()
    else:
        transform = None

    # 2-column grid (1 column only if there's just a single threshold) --
    # keeps each panel roughly square instead of one long stack, which is
    # also why the title is split into two short lines below rather than
    # one line that would overflow a narrower panel.
    ncols = 2 if len(thresholds) > 1 else 1
    nrows = (len(thresholds) + ncols - 1) // ncols

    fig, axes = plt.subplots(
        nrows, ncols, figsize=(6.5 * ncols, 4.3 * nrows), dpi=150,
        subplot_kw=subplot_kw, squeeze=False,
    )
    axes_flat = axes.flatten()
    fig.patch.set_facecolor(CHART_SURFACE)

    mesh = None
    for idx, threshold in enumerate(thresholds):
        row, col = divmod(idx, ncols)
        ax = axes_flat[idx]
        ax.set_facecolor(CHART_SURFACE)
        slope = slope_maps[threshold]
        pval = pvalue_maps[threshold]

        plot_kwargs = dict(cmap=DIVERGING_CMAP, vmin=-vmax, vmax=vmax, shading="auto")
        if HAVE_CARTOPY:
            mesh = ax.pcolormesh(lon, lat, slope, transform=transform, **plot_kwargs)
            ax.add_feature(cfeature.LAND, facecolor=INK_MUTED, zorder=2, alpha=0.25)
            ax.coastlines(color=INK_SECONDARY, linewidth=0.6, zorder=3)
            nonsig = pval >= ALPHA
            if nonsig.any():
                ax.contourf(
                    lon, lat, nonsig.astype(float), levels=[0.5, 1.5],
                    colors="none", hatches=["....."], transform=transform, zorder=4,
                )
            # cartopy's GeoAxes.axhline forbids a `transform` kwarg -- it
            # always draws in the axes' own projected data coordinates,
            # which for PlateCarree means the y-value IS degrees latitude
            # regardless of central_longitude, so this still lands the
            # lines at the correct 20 degN/20 degS.
            ax.axhline(20, color=INK_SECONDARY, linewidth=0.8, linestyle=(0, (4, 3)), zorder=3)
            ax.axhline(-20, color=INK_SECONDARY, linewidth=0.8, linestyle=(0, (4, 3)), zorder=3)
            ax.set_global()
        else:
            mesh = ax.pcolormesh(lon, lat, slope, **plot_kwargs)
            nonsig = pval >= ALPHA
            if nonsig.any():
                ax.contourf(lon, lat, nonsig.astype(float), levels=[0.5, 1.5],
                            colors="none", hatches=["....."], zorder=4)
            ax.axhline(20, color=INK_SECONDARY, linewidth=0.8, linestyle=(0, (4, 3)))
            ax.axhline(-20, color=INK_SECONDARY, linewidth=0.8, linestyle=(0, (4, 3)))
            # Only label the bottom row / left column of the grid so the
            # small multiples don't repeat the same axis label on every
            # panel.
            if row == nrows - 1:
                ax.set_xlabel("Longitude (°E)", color=INK_SECONDARY, fontsize=9)
            if col == 0:
                ax.set_ylabel("Latitude", color=INK_SECONDARY, fontsize=9)
            ax.tick_params(colors=INK_SECONDARY, labelsize=8)
            for spine in ax.spines.values():
                spine.set_color(AXIS_LINE)

        # Two short lines instead of one long one -- with 2 columns each
        # panel is roughly half as wide, so a single "> 10°C -- pattern
        # explains ..." line would overflow.
        title = f"({chr(ord('a') + idx)}) > {threshold}°C"
        if skill is not None and threshold in skill:
            fit = skill[threshold]
            title += f"\nR² = {fit['r2'] * 100:.1f}%  (p = {fit['pvalue']:.1e}, n = {fit['n']})"
        ax.set_title(title, fontsize=10, color=INK_PRIMARY, loc="left", pad=6, linespacing=1.4)

    # Hide any unused trailing panels (e.g. an odd number of thresholds
    # leaves one empty cell in the last row).
    for idx in range(len(thresholds), len(axes_flat)):
        axes_flat[idx].axis("off")

    # This suptitle wraps to 3 lines, taller than the 2-line panel titles
    # below it -- give it its own headroom above the axes grid (top=) and
    # push it up further still (y=) so it clears the top row's titles
    # rather than overlapping them.
    fig.subplots_adjust(top=0.80)
    fig.suptitle(
        f"SST Anomaly Regressed onto Detrended d(WWV Anomaly)/dt — {pretty_region}\n"
        "(°C per 1σ of standardized, detrended WWV tendency; hatching = local "
        f"coefficient not significant at p<{ALPHA}; dashed lines mark 20°N/20°S;\n"
        "per-panel r² is the real, undetrended WWV tendency's variance explained "
        "by projecting the further-detrended SST field onto this pattern -- "
        "see ersst_wwv_regression_detrended_projection.py's module docstring)",
        fontsize=12, color=INK_PRIMARY, fontweight="bold", y=1.12,
    )

    used_axes = axes_flat[: len(thresholds)].tolist()
    cbar = fig.colorbar(mesh, ax=used_axes, orientation="vertical",
                         fraction=0.035, pad=0.03)
    cbar.set_label("Regression coefficient (°C per 1σ, detrended predictor)",
                   color=INK_SECONDARY, fontsize=9)
    cbar.ax.tick_params(colors=INK_SECONDARY, labelsize=8)
    cbar.outline.set_edgecolor(AXIS_LINE)

    output_dir.mkdir(parents=True, exist_ok=True)
    out_path = output_dir / f"ersst_regression_{region_code.lower().replace('-', '_')}.png"
    fig.savefig(out_path, facecolor=fig.get_facecolor(), bbox_inches="tight")
    if SHOW_PLOTS:
        plt.show()
    plt.close(fig)
    return out_path


def plot_region_regression_by_month(
    lon: np.ndarray,
    lat: np.ndarray,
    slope_by_month: dict[int, np.ndarray],   # {calendar month 1-12: (ny, nx) slope map}
    pvalue_by_month: dict[int, np.ndarray],
    region_code: str,
    threshold: int,
    output_dir: Path,
    vmax: float,
    window_radius: int = MONTH_WINDOW_RADIUS,
    predictand_qualifier: str = "Detrended",
    filename_suffix: str = "",
    layouts: tuple[str, ...] | None = None,
) -> Path:
    """Draw the by-calendar-month SST pattern maps in each layout listed in
    `layouts` (default MAP_LAYOUTS): "months" = the full 12-month grid,
    "seasons" = the simplified publication 2x2 figure of PUBLICATION_MONTHS
    (DJF/MAM/JJA/SON for the default 3-month windows). Returns the path of
    the first layout's figure; every layout's path is printed. All other
    arguments are documented on _plot_by_month_panels()."""
    layouts = tuple(layouts) if layouts is not None else tuple(MAP_LAYOUTS)
    paths = []
    for layout in layouts:
        if layout == "months":
            months = sorted(slope_by_month.keys())
            paths.append(_plot_by_month_panels(
                lon, lat, slope_by_month, pvalue_by_month, region_code, threshold,
                output_dir, vmax, window_radius, predictand_qualifier,
                filename_suffix, months=months, layout="months"))
        elif layout == "seasons":
            months = [mo for mo in PUBLICATION_MONTHS if mo in slope_by_month]
            if not months:
                print(f"  (no PUBLICATION_MONTHS available for the seasons layout; skipped)")
                continue
            paths.append(_plot_by_month_panels(
                lon, lat, slope_by_month, pvalue_by_month, region_code, threshold,
                output_dir, vmax, window_radius, predictand_qualifier,
                filename_suffix, months=months, layout="seasons"))
        else:
            raise ValueError(f"unknown map layout {layout!r}; use 'seasons' and/or 'months'")
    for extra in paths[1:]:
        print(f"  wrote {extra}")
    return paths[0]


def _season_title(month: int, window_radius: int) -> str:
    """'DJF (Dec-Jan-Feb)' for a 3-month window; otherwise 'Centered on Jan'
    (plus the window when radius>0)."""
    if window_radius == 1:
        win = [_MONTH_NAMES[m - 1] for m in _month_window(month, 1)]
        return f"{''.join(w[0] for w in win)} ({'-'.join(win)})"
    title = f"Centered on {_MONTH_NAMES[month - 1]}"
    if window_radius > 0:
        title += f" ({_month_window_label(month, window_radius)})"
    return title


def _plot_by_month_panels(
    lon: np.ndarray,
    lat: np.ndarray,
    slope_by_month: dict[int, np.ndarray],   # {calendar month 1-12: (ny, nx) slope map}
    pvalue_by_month: dict[int, np.ndarray],
    region_code: str,
    threshold: int,
    output_dir: Path,
    vmax: float,
    window_radius: int = MONTH_WINDOW_RADIUS,
    predictand_qualifier: str = "Detrended",
    filename_suffix: str = "",
    months: list[int] | None = None,
    layout: str = "months",
) -> Path:
    """One figure per region x threshold of the by-calendar-month SST
    patterns from regression_map_by_month() (see the module docstring's
    MONTH-STRATIFIED PATTERN DIAGNOSIS section), hatched where not
    significant at alpha=ALPHA -- the direct visual check for whether the
    SST configuration associated with WWV build-up/draw-down varies by
    season. Styled like plot_region_regression() (same colormap/hatching/
    20°N-20°S reference lines), keyed by month instead of by threshold.

    `months` selects which calendar months are drawn (default: every month
    in `slope_by_month`). `layout="months"` is the 4-column diagnostic grid
    (panel titles like "Jan (Dec-Jan-Feb)", the window per `window_radius`;
    files ..._by_month_...). `layout="seasons"` is the simplified
    publication figure: a 2-column grid of large, lettered panels titled
    DJF/MAM/JJA/SON when window_radius=1 (otherwise "Centered on Jan" ...),
    300 dpi, files ..._by_season_... (abbreviated "by_seas").

    `predictand_qualifier` (default "Detrended") names, in the suptitle/
    colorbar, which WWV tendency the pattern was diagnosed against -- pass
    "Real (undetrended)" for trend-retained or modulation pathways.
    `filename_suffix` (default "", the original filename) distinguishes
    additional pathways' files (e.g. "_trend_pattern").
    """
    if months is None:
        months = sorted(slope_by_month.keys())
    seasons = layout == "seasons"
    pretty_region = _prettify_region(region_code)

    subplot_kw = {}
    if HAVE_CARTOPY:
        proj = ccrs.PlateCarree(central_longitude=180)
        subplot_kw = {"projection": proj}
        transform = ccrs.PlateCarree()
    else:
        transform = None

    if seasons:
        # Publication layout: 2 columns, big panels, larger type.
        ncols = 2
        nrows = (len(months) + ncols - 1) // ncols
        figsize = (8.0 * ncols, 4.5 * nrows)
        title_fs, tick_fs, label_fs, sup_fs = 15, 10, 11, 15
    else:
        ncols = 4
        nrows = (len(months) + ncols - 1) // ncols
        figsize = (4.6 * ncols, 3.4 * nrows)
        title_fs, tick_fs, label_fs, sup_fs = 10, 7, 8, 12

    fig, axes = plt.subplots(
        nrows, ncols, figsize=figsize, dpi=300 if seasons else 150,
        subplot_kw=subplot_kw, squeeze=False,
    )
    axes_flat = axes.flatten()
    fig.patch.set_facecolor(CHART_SURFACE)

    mesh = None
    for idx, month in enumerate(months):
        row, col = divmod(idx, ncols)
        ax = axes_flat[idx]
        ax.set_facecolor(CHART_SURFACE)
        slope = slope_by_month[month]
        pval = pvalue_by_month[month]

        plot_kwargs = dict(cmap=DIVERGING_CMAP, vmin=-vmax, vmax=vmax, shading="auto")
        if HAVE_CARTOPY:
            mesh = ax.pcolormesh(lon, lat, slope, transform=transform, **plot_kwargs)
            ax.add_feature(cfeature.LAND, facecolor=INK_MUTED, zorder=2, alpha=0.25)
            ax.coastlines(color=INK_SECONDARY, linewidth=0.5, zorder=3)
            nonsig = pval >= ALPHA
            if nonsig.any():
                ax.contourf(
                    lon, lat, nonsig.astype(float), levels=[0.5, 1.5],
                    colors="none", hatches=["....."], transform=transform, zorder=4,
                )
            ax.axhline(20, color=INK_SECONDARY, linewidth=0.6, linestyle=(0, (4, 3)), zorder=3)
            ax.axhline(-20, color=INK_SECONDARY, linewidth=0.6, linestyle=(0, (4, 3)), zorder=3)
            ax.set_global()
        else:
            mesh = ax.pcolormesh(lon, lat, slope, **plot_kwargs)
            nonsig = pval >= ALPHA
            if nonsig.any():
                ax.contourf(lon, lat, nonsig.astype(float), levels=[0.5, 1.5],
                            colors="none", hatches=["....."], zorder=4)
            ax.axhline(20, color=INK_SECONDARY, linewidth=0.6, linestyle=(0, (4, 3)))
            ax.axhline(-20, color=INK_SECONDARY, linewidth=0.6, linestyle=(0, (4, 3)))
            if row == nrows - 1:
                ax.set_xlabel("Longitude (°E)", color=INK_SECONDARY, fontsize=label_fs)
            if col == 0:
                ax.set_ylabel("Latitude", color=INK_SECONDARY, fontsize=label_fs)
            ax.tick_params(colors=INK_SECONDARY, labelsize=tick_fs)
            for spine in ax.spines.values():
                spine.set_color(AXIS_LINE)

        if seasons:
            title = f"({'abcdefgh'[idx]}) {_season_title(month, window_radius)}"
        else:
            title = _MONTH_NAMES[month - 1]
            if window_radius > 0:
                title = f"{title} ({_month_window_label(month, window_radius)})"
        ax.set_title(title, fontsize=title_fs, color=INK_PRIMARY, loc="left", pad=4)

    for idx in range(len(months), len(axes_flat)):
        axes_flat[idx].axis("off")

    if seasons:
        import textwrap
        # Long qualifiers (e.g. the amplitude-constrained early/late maps') are wrapped
        # onto their own title line(s) so the title never runs wider than the figure; the
        # suptitle is anchored with va="bottom" just above the panels so extra lines grow
        # UPWARD instead of colliding with the panel titles or the colorbar.
        long_q = len(predictand_qualifier) > 40   # e.g. the modulated / amplitude-constrained early-late maps
        if long_q:
            title_lines = (["SST Anomaly Regressed onto d(WWV Anomaly)/dt, by Season"]
                           + textwrap.wrap(f"({predictand_qualifier})", width=88)
                           + [f"{pretty_region}, > {threshold}°C"])
        else:
            title_lines = textwrap.wrap(
                f"SST Anomaly Regressed onto {predictand_qualifier} d(WWV Anomaly)/dt, by Season", width=88
            ) + [f"{pretty_region}, > {threshold}°C"]
        fig.subplots_adjust(top=0.88 - 0.035 * max(0, len(title_lines) - 2), bottom=0.13,
                            hspace=0.18, wspace=0.06)
        fig.suptitle("\n".join(title_lines), fontsize=sup_fs, color=INK_PRIMARY, fontweight="bold",
                     x=0.5, y=0.995, va="top")
        q_note = "" if long_q else f", {predictand_qualifier.lower()}"
        note = (f"°C per 1σ of each season's standardized{q_note} WWV tendency; "
                f"hatching = local coefficient not significant at p<{ALPHA}; dashed lines mark 20°N/20°S")
        fig.text(0.5, 0.004, "\n".join(textwrap.wrap(note, width=160)),
                 ha="center", va="bottom", fontsize=10, color=INK_SECONDARY)
    else:
        fig.subplots_adjust(top=0.86)
        fig.suptitle(
            f"SST Anomaly Regressed onto {predictand_qualifier} d(WWV Anomaly)/dt, by Calendar Month\n"
            f"{pretty_region}, > {threshold}°C\n"
            f"(°C per 1σ of that month's standardized, {predictand_qualifier.lower()} WWV tendency; hatching = "
            f"local coefficient not significant at p<{ALPHA}; dashed lines mark 20°N/20°S)",
            fontsize=sup_fs, color=INK_PRIMARY, fontweight="bold", y=1.06,
        )

    used_axes = axes_flat[: len(months)].tolist()
    cbar = fig.colorbar(mesh, ax=used_axes, orientation="vertical",
                         fraction=0.03 if seasons else 0.025, pad=0.02)
    if seasons:
        # Two rows so the label never outgrows the colorbar (the qualifier is in the title).
        cbar.set_label("Regression coefficient\n(°C per 1σ of the WWV tendency)",
                       color=INK_SECONDARY, fontsize=label_fs + 1, labelpad=8)
    else:
        cbar.set_label(f"Regression coefficient (°C per 1σ, {predictand_qualifier.lower()} predictor)",
                       color=INK_SECONDARY, fontsize=9)
    cbar.ax.tick_params(colors=INK_SECONDARY, labelsize=tick_fs + 1 if seasons else 8)
    cbar.outline.set_edgecolor(AXIS_LINE)

    output_dir.mkdir(parents=True, exist_ok=True)
    out_path = output_dir / abbreviate_filename(
        f"ersst_regression_by_{'season' if seasons else 'month'}{filename_suffix}_{region_code.lower().replace('-', '_')}_thr{threshold}.png"
    )
    fig.savefig(out_path, facecolor=fig.get_facecolor(), bbox_inches="tight")
    if SHOW_PLOTS:
        plt.show()
    plt.close(fig)
    return out_path


def plot_region_cumulative(
    cumulative_by_threshold: dict[int, tuple[pd.Series, pd.Series]],  # {threshold: (actual_cum, implied_cum)}
    skill: dict[int, dict],
    region_code: str,
    output_dir: Path,
    domain_label: str = "Global SST",
    filename_suffix: str = "",
    divergence_ci_by_threshold: dict[int, tuple[pd.Series, pd.Series]] | None = None,
    divergence_p_by_threshold: dict[int, float] | None = None,
    band_by_threshold: dict[int, tuple[pd.Series, pd.Series]] | None = None,
    band_label: str = "Pattern-uncertainty range (leave-one-year-out)",
    implied_label: str = "Implied by SST pattern",
    reconstruction_subject: str = "SST-Pattern-Implied",
) -> Path:
    """One figure per region: one panel per temperature threshold (same
    2-column small-multiple layout as plot_region_regression), each
    showing the actual (solid) vs. implied (dashed) cumulative WWV
    tendency from build_implied_cumulative(), both zeroed at t=0. The
    implied curve integrates the slope*PC(t) term ONLY (no intercept --
    see build_implied_cumulative()'s WHY THE INTERCEPT IS EXCLUDED note),
    so any resemblance between the two curves' shapes -- including a
    shared long-term trend -- has to come from the predictor's own
    structure rather than being guaranteed by construction. This is the
    direct visual test of how much real WWV variability -- trend
    included, since both curves accumulate it, but especially the
    shorter-term wiggles on top of it -- the predictor behind the implied
    curve can reconstruct on its own, complementing the r^2 numbers
    already annotated on the regression maps.

    `implied_label` (legend text) and `reconstruction_subject` (used in
    the figure suptitle, e.g. "Cumulative WWV Tendency: Actual vs.
    {reconstruction_subject}") default to this function's original
    SST-pattern wording so every existing call site keeps its exact
    current figure text; a caller reconstructing from a DIFFERENT kind of
    predictor (e.g. era5_solar_mechanism.py's single external index,
    which has no spatial "pattern" step at all) overrides both so the
    figure doesn't claim an SST pattern produced it.

    `domain_label` names which SST data went into the PC projection this
    figure is built from (e.g. "Global SST" vs. "Tropical SST (23°S-23°N)
    only") -- the PATTERN itself (from plot_region_regression) is always
    the same regardless, only step 2's projection domain changes. Pass a
    matching `filename_suffix` (e.g. "_tropical") so the two variants
    don't overwrite each other.

    `divergence_ci_by_threshold`, if given, is {threshold: (lower, upper)}
    -- the implied curve plus the pointwise 2.5th/97.5th percentile envelope
    of bootstrap_phase_randomization_divergence()'s null divergence
    trajectories (see the module docstring's CURVE-SIMILARITY SIGNIFICANCE
    TEST section), i.e. the range 'actual' could plausibly occupy around
    'implied' if the diagnosed pattern were really just a spuriously-fitted
    response to an index with no real relationship to WWV. Drawn as a
    shaded band behind the actual/implied lines so it's visually obvious
    whether the actual curve stays within what an unrelated index could
    produce or strays outside it. This band is a visual diagnostic, NOT a
    multiple-testing-corrected test by itself -- the max-|divergence|
    p-value (`divergence_p_by_threshold`, annotated in the title as
    "no-relationship p") is the primary significance statement: small means
    the null of "no real relationship" is rejected (genuine skill), large
    means an unrelated index of similar spectral character could fit about
    this well by chance.

    `band_by_threshold`, if given, is a DIFFERENT kind of band: {threshold:
    (lower, upper)} built from project_onto_monthly_patterns_loyo()'s
    pattern-uncertainty "high"/"low" companion PC(t) series run back
    through build_implied_cumulative() with the SAME fit (slope only) as
    the central implied curve -- so it shows how much the RECONSTRUCTION
    would shift if the diagnosed pattern itself had landed at the high or
    low end of its leave-one-year-out cross-validation spread, holding the
    PC-to-tendency conversion fixed. This is NOT a significance test (it
    says nothing about whether the relationship is distinguishable from
    chance) and is unrelated to `divergence_ci_by_threshold` -- both can be
    drawn on the same figure if ever wanted (distinct colors), though in
    practice only one tends to be relevant at a time.
    """
    thresholds = sorted(cumulative_by_threshold.keys())
    pretty_region = _prettify_region(region_code)

    ncols = 2 if len(thresholds) > 1 else 1
    nrows = (len(thresholds) + ncols - 1) // ncols

    # A no-relationship p-value, and/or an autocorrelation-adjusted p-value
    # (see regress_timeseries_with_autocorr_pvalue()), each add one more
    # line to each panel's title beyond the plain 2-line layout, so extra
    # headroom above the axes grid (and the suptitle pushed up to clear it)
    # scales with however many of those extra lines are actually present.
    has_autocorr_line = any("pvalue_autocorr_adj" in (fit or {}) for fit in skill.values())
    has_bootstrap_line = divergence_p_by_threshold is not None
    extra_title_lines = int(has_autocorr_line) + int(has_bootstrap_line)
    row_height = 3.6 + 0.7 * extra_title_lines

    fig, axes = plt.subplots(
        nrows, ncols, figsize=(6.5 * ncols, row_height * nrows), dpi=150, squeeze=False,
    )
    axes_flat = axes.flatten()
    fig.patch.set_facecolor(CHART_SURFACE)

    for idx, threshold in enumerate(thresholds):
        row, col = divmod(idx, ncols)
        ax = axes_flat[idx]
        ax.set_facecolor(CHART_SURFACE)
        actual_cum, implied_cum = cumulative_by_threshold[threshold]

        ax.xaxis.set_major_locator(mdates.YearLocator(base=5))
        ax.xaxis.set_major_formatter(mdates.DateFormatter("%Y"))
        ax.xaxis.set_minor_locator(mdates.YearLocator(base=1))
        ax.grid(True, which="major", axis="both", color=GRIDLINE, linewidth=0.8, zorder=0)
        ax.set_axisbelow(True)
        for spine in ax.spines.values():
            spine.set_color(AXIS_LINE)
        ax.spines["top"].set_visible(False)
        ax.spines["right"].set_visible(False)
        ax.tick_params(axis="y", which="major", colors=INK_SECONDARY, labelsize=8)
        # Tick marks and gridlines stay on every panel (set above/below,
        # unconditionally); only the numeric year LABELS are restricted to
        # the bottom row -- with >1 row, an upper row's "1990 1995 2000..."
        # labels otherwise sit right on top of the next row's panel title.
        ax.tick_params(axis="x", which="major", colors=INK_SECONDARY, labelsize=8,
                        direction="in", length=5, labelbottom=(row == nrows - 1))
        ax.tick_params(axis="x", which="minor", colors=AXIS_LINE, direction="in", length=3)
        ax.axhline(0.0, color=AXIS_LINE, linewidth=1.0, zorder=1)

        if divergence_ci_by_threshold is not None and threshold in divergence_ci_by_threshold:
            lower, upper = divergence_ci_by_threshold[threshold]
            ax.fill_between(lower.index, lower.to_numpy(), upper.to_numpy(),
                             color=INK_MUTED, alpha=0.25, linewidth=0, zorder=2)

        if band_by_threshold is not None and threshold in band_by_threshold:
            band_lower, band_upper = band_by_threshold[threshold]
            ax.fill_between(band_lower.index, band_lower.to_numpy(), band_upper.to_numpy(),
                             color=IMPLIED_COLOR, alpha=0.18, linewidth=0, zorder=2)

        ax.plot(actual_cum.index, actual_cum.to_numpy(), color=INK_PRIMARY,
                 linewidth=1.8, solid_capstyle="round", zorder=3)
        ax.plot(implied_cum.index, implied_cum.to_numpy(), color=IMPLIED_COLOR,
                 linewidth=1.8, linestyle=(0, (6, 3)), zorder=3)
        add_volcano_markers(ax)

        if row == nrows - 1:
            ax.set_xlabel("Date", color=INK_SECONDARY, fontsize=9)
        if col == 0:
            ax.set_ylabel("Cumulative tendency (km³)", color=INK_SECONDARY, fontsize=9)

        title = f"({chr(ord('a') + idx)}) > {threshold}°C"
        fit = skill.get(threshold)
        if fit is not None:
            title += f"\nR² = {fit['r2'] * 100:.1f}%  (p = {fit['pvalue']:.1e}, n = {fit['n']})"
            if "pvalue_autocorr_adj" in fit:
                title += (f"\nautocorr-adj. p = {fit['pvalue_autocorr_adj']:.1e} "
                          f"(n_eff = {fit['n_eff']:.0f})")
        if divergence_p_by_threshold is not None and threshold in divergence_p_by_threshold:
            title += f"\nno-relationship p = {divergence_p_by_threshold[threshold]:.3f}"
        ax.set_title(title, fontsize=10, color=INK_PRIMARY, loc="left", pad=6, linespacing=1.4)

    for idx in range(len(thresholds), len(axes_flat)):
        axes_flat[idx].axis("off")

    legend_handles = [
        Line2D([0], [0], color=INK_PRIMARY, linewidth=1.8, label="Actual (undetrended tendency)"),
        Line2D([0], [0], color=IMPLIED_COLOR, linewidth=1.8, linestyle=(0, (6, 3)),
               label=implied_label),
    ]
    if divergence_ci_by_threshold is not None:
        legend_handles.append(
            Patch(facecolor=INK_MUTED, alpha=0.25, label="95% CI, phase-randomized no-relationship null")
        )
    if band_by_threshold is not None:
        legend_handles.append(Patch(facecolor=IMPLIED_COLOR, alpha=0.18, label=band_label))
    if SHOW_VOLCANIC_MARKERS:
        legend_handles.append(volcano_legend_handle())
    # Below the grid rather than in a corner -- a top-corner legend collides
    # with that panel's own two-line title once there's more than one row.
    fig.legend(handles=legend_handles, loc="lower center", bbox_to_anchor=(0.5, -0.02),
               ncol=len(legend_handles), frameon=False, fontsize=9, labelcolor=INK_PRIMARY)

    # hspace reserves vertical room BETWEEN rows for each panel's own
    # multi-line title (drawn inside the axes via ax.set_title(loc="left"),
    # not floating above it) -- with the default (near-zero) hspace, a
    # lower row's title text lands on top of the row above's plot area/tick
    # labels whenever there's more than one row. Every panel always has at
    # least 2 title lines ("> X C" and "R2 = ..."); each optional extra
    # line (autocorr-adjusted p, no-relationship p) needs further room.
    fig.subplots_adjust(top=0.88 - 0.08 * extra_title_lines, hspace=0.38 + 0.16 * extra_title_lines)
    fig.suptitle(
        f"Cumulative WWV Tendency: Actual vs. {reconstruction_subject} ({domain_label}) — {pretty_region}\n"
        "(both series are cumulative sums, zeroed at t=0 / first common month; "
        "comparing their shapes shows how much real WWV variability the predictor reconstructs)",
        fontsize=12, color=INK_PRIMARY, fontweight="bold", y=1.0 + 0.09 * extra_title_lines,
    )

    output_dir.mkdir(parents=True, exist_ok=True)
    out_path = output_dir / abbreviate_filename(
        f"ersst_cumulative{filename_suffix}_{region_code.lower().replace('-', '_')}.png"
    )
    fig.savefig(out_path, facecolor=fig.get_facecolor(), bbox_inches="tight")
    if SHOW_PLOTS:
        plt.show()
    plt.close(fig)
    return out_path


def plot_index_comparison(
    comparison_by_threshold: dict[int, pd.DataFrame],  # {threshold: compare_pc_to_climate_indices() result}
    region_code: str,
    output_dir: Path,
    domain_label: str = "Global SST",
    filename_suffix: str = "",
) -> Path:
    """One figure per region: one panel per temperature threshold, each a
    lag-correlation curve (see compare_pc_to_climate_indices()) of that
    threshold's PC(t) against every reference climate index, one line per
    index. A vertical line at lag=0 and a horizontal line at r=0 orient the
    reader; each index's strongest-|r| lag is annotated in the title and
    marked with a dot on its curve.

    `domain_label` / `filename_suffix` follow the same convention as
    plot_region_cumulative() (e.g. "Tropical SST (23°S-23°N) only" /
    "_tropical") so the global- and tropical-domain PC comparisons don't
    overwrite each other.
    """
    thresholds = sorted(comparison_by_threshold.keys())
    pretty_region = _prettify_region(region_code)
    index_names = sorted({name for df in comparison_by_threshold.values() for name in df["index"].unique()})

    ncols = 2 if len(thresholds) > 1 else 1
    nrows = (len(thresholds) + ncols - 1) // ncols
    n_title_lines = 1 + len(index_names)  # "> X C" plus one line per index
    row_height = 3.2 + 0.35 * max(0, n_title_lines - 2)

    fig, axes = plt.subplots(nrows, ncols, figsize=(6.5 * ncols, row_height * nrows), dpi=150, squeeze=False)
    axes_flat = axes.flatten()
    fig.patch.set_facecolor(CHART_SURFACE)

    for idx, threshold in enumerate(thresholds):
        row, col = divmod(idx, ncols)
        ax = axes_flat[idx]
        ax.set_facecolor(CHART_SURFACE)
        df = comparison_by_threshold[threshold]

        ax.grid(True, which="major", axis="both", color=GRIDLINE, linewidth=0.8, zorder=0)
        ax.set_axisbelow(True)
        for spine in ax.spines.values():
            spine.set_color(AXIS_LINE)
        ax.spines["top"].set_visible(False)
        ax.spines["right"].set_visible(False)
        ax.tick_params(axis="y", colors=INK_SECONDARY, labelsize=8)
        # Tick marks stay on every panel; only the numeric lag-month LABELS
        # are restricted to the bottom row, same reasoning as plot_region_
        # cumulative() -- this figure's titles run several lines long (one
        # per reference index), so an upper row's tick labels otherwise
        # collide with the next row's title text.
        ax.tick_params(axis="x", colors=INK_SECONDARY, labelsize=8, labelbottom=(row == nrows - 1))
        ax.axhline(0.0, color=AXIS_LINE, linewidth=1.0, zorder=1)
        ax.axvline(0.0, color=AXIS_LINE, linewidth=0.8, linestyle=(0, (4, 3)), zorder=1)

        title_lines = [f"({chr(ord('a') + idx)}) > {threshold}°C"]
        for i, name in enumerate(index_names):
            color = INDEX_LINE_COLORS[i % len(INDEX_LINE_COLORS)]
            sub = df[df["index"] == name].sort_values("lag_months")
            if sub.empty:
                continue
            ax.plot(sub["lag_months"], sub["r"], color=color, linewidth=1.8, zorder=3, label=name)
            best = sub.loc[sub["r"].abs().idxmax()]
            ax.plot(best["lag_months"], best["r"], marker="o", markersize=5, color=color, zorder=4)
            title_lines.append(
                f"{name}: r = {best['r']:+.2f} @ lag {best['lag_months']:+.0f}mo "
                f"(p = {best['pvalue']:.1e}, n = {int(best['n'])})"
            )

        ax.set_ylim(-1.0, 1.0)
        if row == nrows - 1:
            ax.set_xlabel("Lag (months, + = index leads PC)", color=INK_SECONDARY, fontsize=9)
        if col == 0:
            ax.set_ylabel("Correlation, r", color=INK_SECONDARY, fontsize=9)
        ax.set_title("\n".join(title_lines), fontsize=10, color=INK_PRIMARY, loc="left", pad=6, linespacing=1.4)

    for idx in range(len(thresholds), len(axes_flat)):
        axes_flat[idx].axis("off")

    legend_handles = [
        Line2D([0], [0], color=INDEX_LINE_COLORS[i % len(INDEX_LINE_COLORS)], linewidth=1.8, label=name)
        for i, name in enumerate(index_names)
    ]
    fig.legend(handles=legend_handles, loc="lower center", bbox_to_anchor=(0.5, -0.02),
               ncol=max(1, len(legend_handles)), frameon=False, fontsize=9, labelcolor=INK_PRIMARY)

    # hspace reserves vertical room between rows for each panel's own
    # n_title_lines-tall title (drawn inside the axes, not floating above
    # it) -- see plot_region_cumulative()'s matching comment. Grows with
    # n_title_lines since this figure's titles get one extra line per
    # reference index compared, so more indices need more room.
    fig.subplots_adjust(
        top=0.80 if n_title_lines > 2 else 0.86,
        hspace=0.30 + 0.16 * (n_title_lines - 1),
    )
    fig.suptitle(
        f"PC(t) vs. Reference Climate Indices, Lag Correlation ({domain_label}) — {pretty_region}\n"
        "(positive lag = the reference index leads PC(t); marker = each index's strongest-|r| lag)",
        fontsize=12, color=INK_PRIMARY, fontweight="bold", y=1.08 if n_title_lines > 2 else 1.02,
    )

    output_dir.mkdir(parents=True, exist_ok=True)
    out_path = output_dir / abbreviate_filename(
        f"ersst_index_comparison{filename_suffix}_{region_code.lower().replace('-', '_')}.png"
    )
    fig.savefig(out_path, facecolor=fig.get_facecolor(), bbox_inches="tight")
    if SHOW_PLOTS:
        plt.show()
    plt.close(fig)
    return out_path


# --------------------------------------------------------------------------
# Main
# --------------------------------------------------------------------------


def main():
    _check_netcdf_backends()

    wwv_diff = load_wwv_diff_csv(WWV_DIFF_CSV)
    wwv_anomaly = load_wwv_anomaly_csv(WWV_ANOMALY_CSV)

    by_region: dict[str, dict[int, str]] = {}
    for col in wwv_diff.columns:
        parsed = _parse_wwv_diff_column(col)
        if parsed is None:
            continue
        threshold, region = parsed
        by_region.setdefault(region, {})[threshold] = col
    if not by_region:
        sys.exit(
            f"No WWV_<N>C_<region>_m3_ddt columns found in {WWV_DIFF_CSV}. "
            "Re-run the updated plot_warm_water_volume.py to regenerate it."
        )
    print(f"Loaded WWV tendency series for regions: {list(by_region.keys())}")

    _ensure_ersst_download(ERSST_LOCAL_PATH, ERSST_URL, force=FORCE_REDOWNLOAD)
    print(f"Loading {ERSST_LOCAL_PATH}...")
    lon, lat, sst_time, sst = load_ersst(ERSST_LOCAL_PATH)
    ny, nx = len(lat), len(lon)
    print(f"ERSST grid: {ny} lat x {nx} lon, {len(sst_time)} months "
          f"({sst_time[0].date()} to {sst_time[-1].date()})")

    sst_2d = sst.reshape(len(sst_time), ny * nx)

    # Flat boolean mask selecting grid cells within the tropical latitude
    # band, in the same row-major flattening as sst_2d's columns (lat varies
    # slowest): lat_full_flat[k] == lat[k // nx] for k in range(ny * nx).
    lat_full_flat = np.repeat(lat, nx)
    tropical_mask_flat = (lat_full_flat >= TROPICAL_LAT_MIN) & (lat_full_flat <= TROPICAL_LAT_MAX)
    print(f"Tropical restriction mask: {tropical_mask_flat.sum()} of {tropical_mask_flat.size} "
          f"grid cells fall within {TROPICAL_LAT_MIN}° to {TROPICAL_LAT_MAX}° latitude")

    climate_indices: dict[str, pd.Series] = {}
    if RUN_INDEX_COMPARISON:
        print("\nLoading reference climate indices for the PC-vs-ENSO/PDO comparison...")
        climate_indices["ONI"] = load_climate_index(
            ONI_LOCAL_PATH, ONI_URL, "ONI", force=FORCE_REDOWNLOAD_INDICES
        )
        climate_indices["PDO"] = load_climate_index(
            PDO_LOCAL_PATH, PDO_URL, "PDO", force=FORCE_REDOWNLOAD_INDICES
        )
        for name, series in climate_indices.items():
            print(f"  {name}: {series.notna().sum()} non-missing months "
                  f"({series.dropna().index[0].date()} to {series.dropna().index[-1].date()})")

    print(f"\nFitting seasonal cycle + linear + quadratic trend over "
          f"{REFERENCE_START} to {REFERENCE_END}, applying across the full record...")
    _, sst_anom_2d = fit_seasonal_trend(sst_time, sst_2d, REFERENCE_START, REFERENCE_END)
    print("(this is the 'unfiltered' SST anomaly field -- seasonal cycle + "
          "1930-2020 trend removed, but NOT detrended a second time -- used "
          "below for step 1's pattern diagnosis, same as ersst_wwv_regression.py)")

    print("\nMATCHED-PERIOD DETRENDING VARIANT: further detrending that "
          "'unfiltered' field for THIS script's step 2 (projection) only -- "
          "fitting and removing an independent linear+quadratic trend at "
          "every grid cell over its own full period of record (not the "
          "distant 1930-2020 reference window)...")
    sst_anom_2d_projection = detrend_linear_quadratic_2d(sst_time, sst_anom_2d)
    print("(sst_anom_2d_projection is what step 2 projects below; step 1's "
          "pattern diagnosis still uses the original sst_anom_2d, unchanged)")

    sst_anom_2d_sst_trend_retained = None
    if RUN_SST_TREND_RETAINED_PATTERN_VARIANT:
        print("\nSST-TREND-RETAINED PATTERN DIAGNOSIS variant: fitting and removing "
              f"ONLY the seasonal cycle (no trend) over {REFERENCE_START} to "
              f"{REFERENCE_END}, applying across the full record...")
        _, sst_anom_2d_sst_trend_retained = fit_seasonal_trend(
            sst_time, sst_2d, REFERENCE_START, REFERENCE_END, include_trend=False
        )
        print("(sst_anom_2d_sst_trend_retained keeps its own real long-term trend -- "
              "used below, paired with the real undetrended WWV tendency, for that "
              "variant's step 1 pattern diagnosis only; step 2 still projects the "
              "SAME sst_anom_2d_projection as every other pathway)")

    print("\nFor each WWV series: detrending (linear+quadratic) its anomaly, "
          "re-differencing to get a detrended tendency, regressing the "
          "unfiltered SST field onto it (step 1), projecting the FURTHER-"
          "DETRENDED SST field back onto that pattern (step 2), and "
          "regressing the REAL undetrended tendency onto that "
          "projection to get variance explained (steps 3-4). Each series is "
          "run twice: once projecting the full (global) SST field, and once "
          "projecting only tropical (23°S-23°N) SST, to see how much of the "
          "predictive skill survives when only tropical SST is allowed to "
          f"contribute -- and, if RUN_LOYO_CV_TEST is on ({RUN_LOYO_CV_TEST}), "
          "a THIRD time with each year's pattern diagnosed from every other "
          "year only (leave-one-year-out cross-validation, see the module "
          "docstring's own section), for a genuinely out-of-sample skill "
          "check without a Monte Carlo null...")

    summary_rows = []
    bootstrap_rows = []
    divergence_rows = []
    index_comparison_rows = []
    cumulative_series_by_col: dict[str, pd.Series] = {}
    # Raw PC(t) projection series (NOT cumulative -- the actual step-2
    # output, one column per region/threshold/domain), exported so a
    # downstream script (e.g. a combined SST+solar joint regression) can
    # reuse the already-diagnosed SST pattern's projection without redoing
    # the expensive step-1/step-2 SST work, which needs the full SST field
    # this script alone loads.
    pc_series_by_col: dict[str, pd.Series] = {}
    for region_code, thresholds in by_region.items():
        # {threshold: {month: (ny, nx) array}} -- nested one level deeper
        # than the old pooled-month slope_maps/pvalue_maps, since there are
        # now up to 12 patterns per threshold instead of one.
        slope_by_month_2d, pvalue_by_month_2d = {}, {}
        skill, cumulative_by_threshold = {}, {}
        skill_tropical, cumulative_by_threshold_tropical = {}, {}
        skill_loyo, cumulative_by_threshold_loyo = {}, {}
        skill_loyo_tropical, cumulative_by_threshold_loyo_tropical = {}, {}
        loyo_band_global, loyo_band_tropical = {}, {}
        comparison_by_threshold, comparison_by_threshold_tropical = {}, {}
        divergence_ci_global, divergence_ci_tropical = {}, {}
        divergence_p_global, divergence_p_tropical = {}, {}
        predictor_std_by_threshold: dict[int, pd.Series] = {}
        original_tendency_by_threshold: dict[int, pd.Series] = {}
        # TREND-RETAINED PATTERN DIAGNOSIS variant (see
        # RUN_TREND_RETAINED_PATTERN_VARIANT's own CONFIG comment): global
        # domain, in-sample and LOYO (plus tropical-only versions of both
        # if RUN_TREND_VARIANTS_TROPICAL).
        skill_trendretained, cumulative_by_threshold_trendretained = {}, {}
        skill_trendretained_loyo, cumulative_by_threshold_trendretained_loyo = {}, {}
        skill_trendretained_tropical, cumulative_by_threshold_trendretained_tropical = {}, {}
        skill_trendretained_loyo_tropical, cumulative_by_threshold_trendretained_loyo_tropical = {}, {}
        slope_by_month_2d_trendretained, pvalue_by_month_2d_trendretained = {}, {}
        # SST-TREND-RETAINED PATTERN DIAGNOSIS variant (see
        # RUN_SST_TREND_RETAINED_PATTERN_VARIANT's own CONFIG comment):
        # global domain, in-sample and LOYO (plus tropical-only versions of
        # both if RUN_TREND_VARIANTS_TROPICAL).
        skill_ssttrendretained, cumulative_by_threshold_ssttrendretained = {}, {}
        skill_ssttrendretained_loyo, cumulative_by_threshold_ssttrendretained_loyo = {}, {}
        skill_ssttrendretained_tropical, cumulative_by_threshold_ssttrendretained_tropical = {}, {}
        skill_ssttrendretained_loyo_tropical, cumulative_by_threshold_ssttrendretained_loyo_tropical = {}, {}
        slope_by_month_2d_ssttrendretained, pvalue_by_month_2d_ssttrendretained = {}, {}
        for threshold, ddt_col in thresholds.items():
            anomaly_col = ddt_col[: -len("_ddt")]
            if anomaly_col not in wwv_anomaly.columns:
                sys.exit(
                    f"Expected a matching column {anomaly_col!r} in "
                    f"{WWV_ANOMALY_CSV} for {ddt_col!r} in {WWV_DIFF_CSV}, "
                    "but it wasn't found. Re-run plot_warm_water_volume.py "
                    "to regenerate both CSVs together."
                )

            # --- Step 1: diagnose the structure on DETRENDED data ---
            anomaly_series = wwv_anomaly[anomaly_col].dropna()
            anomaly_detrended = detrend_linear_quadratic(anomaly_series)
            # reindex back onto the full continuous monthly grid before
            # differencing, so centered_diff's positional neighbors really
            # are 1 month apart (gap months, and now the trend-fit months
            # dropped by dropna(), come back as NaN, which centered_diff
            # already propagates correctly around).
            anomaly_detrended_full = anomaly_detrended.reindex(wwv_anomaly.index)
            tendency_detrended = centered_diff(anomaly_detrended_full).dropna()
            predictor_std = (tendency_detrended - tendency_detrended.mean()) / tendency_detrended.std()

            # --- Step 1 (MONTH-STRATIFIED -- see the module docstring's
            # MONTH-STRATIFIED PATTERN DIAGNOSIS section): a separate
            # pattern per calendar month, rather than one pooled pattern.
            # Still regressed against the ORIGINAL 'unfiltered' field,
            # unchanged from this variant's usual step 1. ---
            monthly = regression_map_by_month(predictor_std, sst_anom_2d, sst_time)
            slope_by_month = {mo: r["slope"] for mo, r in monthly.items()}
            slope_by_month_2d[threshold] = {mo: s.reshape(ny, nx) for mo, s in slope_by_month.items()}
            pvalue_by_month_2d[threshold] = {mo: r["pvalue"].reshape(ny, nx) for mo, r in monthly.items()}
            n_common_vals = [r["n_common"] for r in monthly.values()]
            n_cells_vals = [int(np.sum(~np.isnan(r["slope"]))) for r in monthly.values()]
            window_note = (
                f"{2 * MONTH_WINDOW_RADIUS + 1}-month window centered on each month"
                if MONTH_WINDOW_RADIUS > 0 else "single calendar month, no window"
            )
            print(f"  {ddt_col}: diagnosed {len(monthly)} monthly patterns ({window_note}; "
                  f"median {int(np.median(n_common_vals))} months/pattern, "
                  f"median {int(np.median(n_cells_vals))} ocean cells regressed per month)")

            # --- Step 2 (MONTH-STRATIFIED): project each calendar month's
            # FURTHER-DETRENDED SST (this script's variant -- see module
            # docstring's MATCHED-PERIOD DETRENDING VARIANT section) only
            # onto THAT month's own pattern (diagnosed from that month's
            # centered window above -- see MONTH_WINDOW_RADIUS), then
            # reassemble PC(t) in the original time order. Note: the
            # PROJECTION here is still restricted to that single calendar
            # month's own SST, never the window -- only the PATTERN
            # DIAGNOSIS (step 1 above) pools the window. ---
            pc = project_onto_monthly_patterns(slope_by_month, sst_anom_2d_projection, sst_time)
            pc_series = pd.Series(pc, index=sst_time, name=f"PC_{ddt_col}")
            pc_series_by_col[f"{ddt_col}_PC_global"] = pc_series

            # --- Step 3-4: regress the REAL, undetrended tendency onto the
            # PC, and report the fraction of its variance explained ---
            original_tendency = wwv_diff[ddt_col].dropna()
            fit = regress_timeseries_with_autocorr_pvalue(pc_series, original_tendency)
            skill[threshold] = fit
            print(f"    -> pattern explains {fit['r2'] * 100:.1f}% of the "
                  f"variance in the real (undetrended) WWV tendency "
                  f"(r={fit['r']:+.3f}, p={fit['pvalue']:.2e}, n={fit['n']})")

            summary_rows.append({
                "region": region_code,
                "threshold_C": threshold,
                "domain": "global",
                "method": "in_sample",
                "r2": fit["r2"],
                "r": fit["r"],
                "slope": fit["slope"],
                "intercept": fit["intercept"],
                "pvalue": fit["pvalue"],
                "n": fit["n"],
            })

            # Cumulative reconstruction: how much of the real WWV
            # variability does this pattern's projection add up to,
            # starting from t=0?
            actual_cum, implied_cum = build_implied_cumulative(pc_series, original_tendency, fit)
            cumulative_by_threshold[threshold] = (actual_cum, implied_cum)
            cumulative_series_by_col[f"{ddt_col}_actual_cum"] = actual_cum
            cumulative_series_by_col[f"{ddt_col}_implied_cum"] = implied_cum

            # --- TREND-RETAINED PATTERN DIAGNOSIS variant (see
            # RUN_TREND_RETAINED_PATTERN_VARIANT's own CONFIG comment): same
            # step 2 projection field (sst_anom_2d_projection) as the
            # detrended-pattern pathway just above, but step 1's PATTERN is
            # diagnosed against the REAL, undetrended tendency
            # (original_tendency) instead of tendency_detrended, so the
            # pattern itself is free to reflect the ocean's long-term trend.
            # Steps 3-4 (regressing original_tendency onto this new PC(t))
            # are otherwise identical to the pathway above. ---
            if RUN_TREND_RETAINED_PATTERN_VARIANT:
                predictor_std_trendretained = (
                    (original_tendency - original_tendency.mean()) / original_tendency.std()
                )
                monthly_tr = regression_map_by_month(predictor_std_trendretained, sst_anom_2d, sst_time)
                slope_by_month_tr = {mo: r["slope"] for mo, r in monthly_tr.items()}
                # Stashed (reshaped to the lat/lon grid) for its own
                # plot_region_regression_by_month() call after the
                # per-threshold loop, exactly like slope_by_month_2d above
                # -- this is the actual SST PATTERN MAP for this pathway;
                # the cumulative-reconstruction figures below show the
                # resulting PC(t)'s skill at reconstructing WWV tendency,
                # not the spatial pattern itself.
                slope_by_month_2d_trendretained[threshold] = {
                    mo: s.reshape(ny, nx) for mo, s in slope_by_month_tr.items()
                }
                pvalue_by_month_2d_trendretained[threshold] = {
                    mo: r["pvalue"].reshape(ny, nx) for mo, r in monthly_tr.items()
                }
                pc_tr = project_onto_monthly_patterns(slope_by_month_tr, sst_anom_2d_projection, sst_time)
                pc_tr_series = pd.Series(pc_tr, index=sst_time, name=f"PC_trendpattern_{ddt_col}")
                pc_series_by_col[f"{ddt_col}_PC_trend_pattern"] = pc_tr_series

                fit_tr = regress_timeseries_with_autocorr_pvalue(pc_tr_series, original_tendency)
                skill_trendretained[threshold] = fit_tr
                print(f"    -> trend-retained-pattern diagnosis explains {fit_tr['r2'] * 100:.1f}% of the "
                      f"variance in the real (undetrended) WWV tendency "
                      f"(r={fit_tr['r']:+.3f}, p={fit_tr['pvalue']:.2e}, n={fit_tr['n']})")

                summary_rows.append({
                    "region": region_code,
                    "threshold_C": threshold,
                    "domain": "global_trend_pattern",
                    "method": "in_sample",
                    "r2": fit_tr["r2"],
                    "r": fit_tr["r"],
                    "slope": fit_tr["slope"],
                    "intercept": fit_tr["intercept"],
                    "pvalue": fit_tr["pvalue"],
                    "n": fit_tr["n"],
                })

                actual_cum_tr, implied_cum_tr = build_implied_cumulative(pc_tr_series, original_tendency, fit_tr)
                cumulative_by_threshold_trendretained[threshold] = (actual_cum_tr, implied_cum_tr)
                cumulative_series_by_col[f"{ddt_col}_actual_cum_trend_pattern"] = actual_cum_tr
                cumulative_series_by_col[f"{ddt_col}_implied_cum_trend_pattern"] = implied_cum_tr

                # Tropical-only projection of the same trend-retained
                # monthly patterns (see RUN_TREND_VARIANTS_TROPICAL).
                if RUN_TREND_VARIANTS_TROPICAL:
                    pc_tr_trop = project_onto_monthly_patterns(
                        slope_by_month_tr, sst_anom_2d_projection, sst_time,
                        restrict_mask=tropical_mask_flat,
                    )
                    pc_tr_trop_series = pd.Series(
                        pc_tr_trop, index=sst_time, name=f"PC_trendpattern_tropical_{ddt_col}"
                    )
                    pc_series_by_col[f"{ddt_col}_PC_trend_pattern_tropical"] = pc_tr_trop_series
                    fit_tr_trop = regress_timeseries_with_autocorr_pvalue(pc_tr_trop_series, original_tendency)
                    skill_trendretained_tropical[threshold] = fit_tr_trop
                    print(f"    -> tropical-only trend-retained-pattern diagnosis explains "
                          f"{fit_tr_trop['r2'] * 100:.1f}% of the variance in the real (undetrended) "
                          f"WWV tendency (r={fit_tr_trop['r']:+.3f}, p={fit_tr_trop['pvalue']:.2e}, "
                          f"n={fit_tr_trop['n']})")
                    summary_rows.append({
                        "region": region_code, "threshold_C": threshold,
                        "domain": "tropical_trend_pattern", "method": "in_sample",
                        "r2": fit_tr_trop["r2"], "r": fit_tr_trop["r"],
                        "slope": fit_tr_trop["slope"], "intercept": fit_tr_trop["intercept"],
                        "pvalue": fit_tr_trop["pvalue"], "n": fit_tr_trop["n"],
                    })
                    actual_cum_tr_trop, implied_cum_tr_trop = build_implied_cumulative(
                        pc_tr_trop_series, original_tendency, fit_tr_trop
                    )
                    cumulative_by_threshold_trendretained_tropical[threshold] = (
                        actual_cum_tr_trop, implied_cum_tr_trop
                    )
                    cumulative_series_by_col[f"{ddt_col}_actual_cum_trend_pattern_tropical"] = actual_cum_tr_trop
                    cumulative_series_by_col[f"{ddt_col}_implied_cum_trend_pattern_tropical"] = implied_cum_tr_trop

            # --- SST-TREND-RETAINED PATTERN DIAGNOSIS variant (see
            # RUN_SST_TREND_RETAINED_PATTERN_VARIANT's own CONFIG comment):
            # step 1 diagnosed against sst_anom_2d_sst_trend_retained (SST's
            # own trend NOT removed, only its seasonal cycle) paired with
            # the REAL, undetrended WWV tendency. Step 2 still projects the
            # SAME further-detrended sst_anom_2d_projection as every other
            # pathway above -- only step 1's SST field changes here.
            if RUN_SST_TREND_RETAINED_PATTERN_VARIANT:
                predictor_std_realtendency = (
                    (original_tendency - original_tendency.mean()) / original_tendency.std()
                )
                monthly_sst_tr = regression_map_by_month(
                    predictor_std_realtendency, sst_anom_2d_sst_trend_retained, sst_time
                )
                slope_by_month_sst_tr = {mo: r["slope"] for mo, r in monthly_sst_tr.items()}
                slope_by_month_2d_ssttrendretained[threshold] = {
                    mo: s.reshape(ny, nx) for mo, s in slope_by_month_sst_tr.items()
                }
                pvalue_by_month_2d_ssttrendretained[threshold] = {
                    mo: r["pvalue"].reshape(ny, nx) for mo, r in monthly_sst_tr.items()
                }
                pc_sst_tr = project_onto_monthly_patterns(
                    slope_by_month_sst_tr, sst_anom_2d_projection, sst_time
                )
                pc_sst_tr_series = pd.Series(pc_sst_tr, index=sst_time, name=f"PC_ssttrendpattern_{ddt_col}")
                pc_series_by_col[f"{ddt_col}_PC_sst_trend_pattern"] = pc_sst_tr_series

                fit_sst_tr = regress_timeseries_with_autocorr_pvalue(pc_sst_tr_series, original_tendency)
                skill_ssttrendretained[threshold] = fit_sst_tr
                print(f"    -> SST-trend-retained-pattern diagnosis explains {fit_sst_tr['r2'] * 100:.1f}% "
                      f"of the variance in the real (undetrended) WWV tendency "
                      f"(r={fit_sst_tr['r']:+.3f}, p={fit_sst_tr['pvalue']:.2e}, n={fit_sst_tr['n']})")

                # --- Downstream-impact diagnostic (added at the user's
                # request, 2026-09-25): a different step-1 PATTERN doesn't
                # necessarily mean a different RECONSTRUCTED PC(t) -- step 2
                # here still projects onto the same already-detrended
                # sst_anom_2d_projection as the plain detrended-pattern
                # pathway, so any part of the new pattern's shape that
                # specifically tracks the SST field's OWN (now-removed)
                # trend has nothing left to multiply against at that step.
                # This correlation says how much the two pathways' PC(t)
                # series actually differ once that filtering happens --
                # i.e. how much the pattern-map difference actually
                # propagates into the cumulative-reconstruction figures
                # below, as opposed to being absorbed by step 2's shared
                # detrended projection field. A value near +1 means the
                # two pathways end up reconstructing nearly the same
                # signal despite the different pattern maps; a lower value
                # means the new pattern is picking up genuinely different
                # (non-trend) SST structure that the plain pathway missed.
                pc_corr_vs_detrended_pattern = float(pc_sst_tr_series.corr(pc_series))
                print(f"    -> PC(t) correlation vs. the detrended-pattern pathway's own PC(t): "
                      f"r={pc_corr_vs_detrended_pattern:+.3f} (how much the reconstructed signal "
                      f"itself differs downstream, not just the diagnosed SST pattern map)")

                summary_rows.append({
                    "region": region_code,
                    "threshold_C": threshold,
                    "domain": "global_sst_trend_pattern",
                    "method": "in_sample",
                    "r2": fit_sst_tr["r2"],
                    "r": fit_sst_tr["r"],
                    "slope": fit_sst_tr["slope"],
                    "intercept": fit_sst_tr["intercept"],
                    "pvalue": fit_sst_tr["pvalue"],
                    "n": fit_sst_tr["n"],
                    "pc_corr_vs_detrended_pattern": pc_corr_vs_detrended_pattern,
                })

                actual_cum_sst_tr, implied_cum_sst_tr = build_implied_cumulative(
                    pc_sst_tr_series, original_tendency, fit_sst_tr
                )
                cumulative_by_threshold_ssttrendretained[threshold] = (actual_cum_sst_tr, implied_cum_sst_tr)
                cumulative_series_by_col[f"{ddt_col}_actual_cum_sst_trend_pattern"] = actual_cum_sst_tr
                cumulative_series_by_col[f"{ddt_col}_implied_cum_sst_trend_pattern"] = implied_cum_sst_tr

                # Tropical-only projection of the same SST-trend-retained
                # monthly patterns (see RUN_TREND_VARIANTS_TROPICAL).
                if RUN_TREND_VARIANTS_TROPICAL:
                    pc_sst_tr_trop = project_onto_monthly_patterns(
                        slope_by_month_sst_tr, sst_anom_2d_projection, sst_time,
                        restrict_mask=tropical_mask_flat,
                    )
                    pc_sst_tr_trop_series = pd.Series(
                        pc_sst_tr_trop, index=sst_time, name=f"PC_ssttrendpattern_tropical_{ddt_col}"
                    )
                    pc_series_by_col[f"{ddt_col}_PC_sst_trend_pattern_tropical"] = pc_sst_tr_trop_series
                    fit_sst_tr_trop = regress_timeseries_with_autocorr_pvalue(
                        pc_sst_tr_trop_series, original_tendency
                    )
                    skill_ssttrendretained_tropical[threshold] = fit_sst_tr_trop
                    print(f"    -> tropical-only SST-trend-retained-pattern diagnosis explains "
                          f"{fit_sst_tr_trop['r2'] * 100:.1f}% of the variance in the real (undetrended) "
                          f"WWV tendency (r={fit_sst_tr_trop['r']:+.3f}, p={fit_sst_tr_trop['pvalue']:.2e}, "
                          f"n={fit_sst_tr_trop['n']})")
                    summary_rows.append({
                        "region": region_code, "threshold_C": threshold,
                        "domain": "tropical_sst_trend_pattern", "method": "in_sample",
                        "r2": fit_sst_tr_trop["r2"], "r": fit_sst_tr_trop["r"],
                        "slope": fit_sst_tr_trop["slope"], "intercept": fit_sst_tr_trop["intercept"],
                        "pvalue": fit_sst_tr_trop["pvalue"], "n": fit_sst_tr_trop["n"],
                    })
                    actual_cum_sst_tr_trop, implied_cum_sst_tr_trop = build_implied_cumulative(
                        pc_sst_tr_trop_series, original_tendency, fit_sst_tr_trop
                    )
                    cumulative_by_threshold_ssttrendretained_tropical[threshold] = (
                        actual_cum_sst_tr_trop, implied_cum_sst_tr_trop
                    )
                    cumulative_series_by_col[
                        f"{ddt_col}_actual_cum_sst_trend_pattern_tropical"] = actual_cum_sst_tr_trop
                    cumulative_series_by_col[
                        f"{ddt_col}_implied_cum_sst_trend_pattern_tropical"] = implied_cum_sst_tr_trop

            # --- ENSO/PDO comparison (see module docstring): does this
            # PC(t) behave like instantaneous ENSO, or like the ocean's
            # longer-memory response to it? ---
            if RUN_INDEX_COMPARISON and climate_indices:
                comparison_global = compare_pc_to_climate_indices(pc_series, climate_indices)
                comparison_by_threshold[threshold] = comparison_global
                for _, row in comparison_global.iterrows():
                    index_comparison_rows.append({
                        "region": region_code, "threshold_C": threshold, "domain": "global",
                        "index": row["index"], "lag_months": row["lag_months"],
                        "r": row["r"], "pvalue": row["pvalue"], "n": row["n"],
                    })
                for name in climate_indices:
                    sub = comparison_global[comparison_global["index"] == name]
                    if sub.empty:
                        continue
                    best = sub.loc[sub["r"].abs().idxmax()]
                    print(f"    -> PC(t) vs {name}: strongest r={best['r']:+.3f} at lag "
                          f"{best['lag_months']:+.0f} months ({name} leads if positive)")

            # --- Tropical-restricted parallel pass: same monthly patterns
            # (from step 1 above, unchanged), but step 2's projection only
            # uses SST within the tropical latitude band. Everything on the
            # WWV side (original_tendency, the detrended predictor, the
            # patterns themselves) is identical to the global pass -- only
            # the SST going into the projection is restricted. ---
            pc_tropical = project_onto_monthly_patterns(
                slope_by_month, sst_anom_2d_projection, sst_time, restrict_mask=tropical_mask_flat
            )
            pc_tropical_series = pd.Series(pc_tropical, index=sst_time, name=f"PC_tropical_{ddt_col}")
            pc_series_by_col[f"{ddt_col}_PC_tropical"] = pc_tropical_series
            fit_tropical = regress_timeseries_with_autocorr_pvalue(pc_tropical_series, original_tendency)
            skill_tropical[threshold] = fit_tropical
            print(f"    -> tropical-only SST pattern explains {fit_tropical['r2'] * 100:.1f}% of the "
                  f"variance in the real (undetrended) WWV tendency "
                  f"(r={fit_tropical['r']:+.3f}, p={fit_tropical['pvalue']:.2e}, n={fit_tropical['n']})")

            summary_rows.append({
                "region": region_code,
                "threshold_C": threshold,
                "domain": "tropical",
                "method": "in_sample",
                "r2": fit_tropical["r2"],
                "r": fit_tropical["r"],
                "slope": fit_tropical["slope"],
                "intercept": fit_tropical["intercept"],
                "pvalue": fit_tropical["pvalue"],
                "n": fit_tropical["n"],
            })

            actual_cum_t, implied_cum_t = build_implied_cumulative(
                pc_tropical_series, original_tendency, fit_tropical
            )
            cumulative_by_threshold_tropical[threshold] = (actual_cum_t, implied_cum_t)
            cumulative_series_by_col[f"{ddt_col}_actual_cum_tropical"] = actual_cum_t
            cumulative_series_by_col[f"{ddt_col}_implied_cum_tropical"] = implied_cum_t

            if RUN_INDEX_COMPARISON and climate_indices:
                comparison_tropical = compare_pc_to_climate_indices(pc_tropical_series, climate_indices)
                comparison_by_threshold_tropical[threshold] = comparison_tropical
                for _, row in comparison_tropical.iterrows():
                    index_comparison_rows.append({
                        "region": region_code, "threshold_C": threshold, "domain": "tropical",
                        "index": row["index"], "lag_months": row["lag_months"],
                        "r": row["r"], "pvalue": row["pvalue"], "n": row["n"],
                    })

            # --- LEAVE-ONE-YEAR-OUT CROSS-VALIDATED SKILL CHECK (see module
            # docstring's own section): same steps 1'-2' as above, but each
            # year's pattern excludes that year from training, so the
            # resulting PC(t) -- and the fit/cumulative reconstruction built
            # from it -- is genuinely out-of-sample everywhere. This is, for
            # now, the active significance check while RUN_BOOTSTRAP_TEST
            # and RUN_DIVERGENCE_TEST above await a month-stratified rework.
            # Cached the same way as the year-block bootstrap, since one run
            # still costs roughly N_YEARS regression_map_by_month() calls. ---
            if RUN_LOYO_CV_TEST:
                loyo_cache_key = _loyo_cache_key(predictor_std, MONTH_WINDOW_RADIUS, LOYO_BUFFER_YEARS, LOYO_BAND_Z)
                loyo_result = load_loyo_cache(region_code, threshold, loyo_cache_key) if USE_LOYO_CACHE else None
                if loyo_result is not None:
                    print(f"    Loaded cached leave-one-year-out cross-validation for {ddt_col} from "
                          f"{_loyo_cache_path(region_code, threshold)} (WWV data, MONTH_WINDOW_RADIUS, "
                          "LOYO_BUFFER_YEARS, and LOYO_BAND_Z all match what's cached -- delete that file, "
                          "or change one of those, to force a re-run)")
                else:
                    # The actual fold count is the number of years the
                    # PREDICTOR covers, not sst_time's own (much longer, for
                    # ERSST) range -- see project_onto_monthly_patterns_
                    # loyo()'s fold-year restriction.
                    n_years_loyo = len(np.unique(predictor_std.dropna().index.year))
                    print(f"    Running leave-one-year-out cross-validation for {ddt_col} "
                          f"({n_years_loyo} folds, one held-out year at a time)...")
                    loyo_result = project_onto_monthly_patterns_loyo(
                        predictor_std, sst_anom_2d, sst_anom_2d_projection, sst_time,
                        tropical_mask=tropical_mask_flat,
                        progress_label=f"{region_code} >{threshold}°C", progress_every=20,
                    )
                    cache_path = save_loyo_cache(region_code, threshold, loyo_cache_key, loyo_result)
                    print(f"    Cached leave-one-year-out results to {cache_path} for reuse next run")

                pc_loyo_series = pd.Series(loyo_result["pc_global"], index=sst_time, name=f"PC_loyo_{ddt_col}")
                fit_loyo = regress_timeseries_with_autocorr_pvalue(pc_loyo_series, original_tendency)
                skill_loyo[threshold] = fit_loyo
                print(f"    -> out-of-sample (LOYO) pattern explains {fit_loyo['r2'] * 100:.1f}% of the "
                      f"variance in the real WWV tendency (r={fit_loyo['r']:+.3f}, p={fit_loyo['pvalue']:.2e}, "
                      f"autocorr-adj p={fit_loyo['pvalue_autocorr_adj']:.2e}, n={fit_loyo['n']}, "
                      f"n_eff={fit_loyo['n_eff']:.0f})")
                actual_cum_loyo, implied_cum_loyo = build_implied_cumulative(pc_loyo_series, original_tendency, fit_loyo)
                cumulative_by_threshold_loyo[threshold] = (actual_cum_loyo, implied_cum_loyo)
                cumulative_series_by_col[f"{ddt_col}_actual_cum_loyocv"] = actual_cum_loyo
                cumulative_series_by_col[f"{ddt_col}_implied_cum_loyocv"] = implied_cum_loyo

                summary_rows.append({
                    "region": region_code, "threshold_C": threshold, "domain": "global",
                    "method": "loyo_cv", "r2": fit_loyo["r2"], "r": fit_loyo["r"],
                    "slope": fit_loyo["slope"], "intercept": fit_loyo["intercept"],
                    "pvalue": fit_loyo["pvalue"], "pvalue_autocorr_adj": fit_loyo["pvalue_autocorr_adj"],
                    "n": fit_loyo["n"], "n_eff": fit_loyo["n_eff"],
                })

                pc_loyo_tropical_series = pd.Series(
                    loyo_result["pc_tropical"], index=sst_time, name=f"PC_loyo_tropical_{ddt_col}"
                )
                fit_loyo_tropical = regress_timeseries_with_autocorr_pvalue(pc_loyo_tropical_series, original_tendency)
                skill_loyo_tropical[threshold] = fit_loyo_tropical
                print(f"    -> out-of-sample (LOYO) tropical-only pattern explains "
                      f"{fit_loyo_tropical['r2'] * 100:.1f}% of the variance "
                      f"(r={fit_loyo_tropical['r']:+.3f}, p={fit_loyo_tropical['pvalue']:.2e}, "
                      f"autocorr-adj p={fit_loyo_tropical['pvalue_autocorr_adj']:.2e}, n={fit_loyo_tropical['n']})")
                actual_cum_loyo_t, implied_cum_loyo_t = build_implied_cumulative(
                    pc_loyo_tropical_series, original_tendency, fit_loyo_tropical
                )
                cumulative_by_threshold_loyo_tropical[threshold] = (actual_cum_loyo_t, implied_cum_loyo_t)
                cumulative_series_by_col[f"{ddt_col}_actual_cum_loyocv_tropical"] = actual_cum_loyo_t
                cumulative_series_by_col[f"{ddt_col}_implied_cum_loyocv_tropical"] = implied_cum_loyo_t

                summary_rows.append({
                    "region": region_code, "threshold_C": threshold, "domain": "tropical",
                    "method": "loyo_cv", "r2": fit_loyo_tropical["r2"], "r": fit_loyo_tropical["r"],
                    "slope": fit_loyo_tropical["slope"], "intercept": fit_loyo_tropical["intercept"],
                    "pvalue": fit_loyo_tropical["pvalue"],
                    "pvalue_autocorr_adj": fit_loyo_tropical["pvalue_autocorr_adj"],
                    "n": fit_loyo_tropical["n"], "n_eff": fit_loyo_tropical["n_eff"],
                })

                # --- Pattern-uncertainty band (see the module docstring's
                # LEAVE-ONE-YEAR-OUT PATTERN UNCERTAINTY BAND section):
                # each year's own out-of-fold pattern shifted by +/-
                # LOYO_BAND_Z times the cross-fold standard deviation of
                # that calendar month's pattern, reprojected, and run
                # through the SAME fit as the central LOYO curve so the
                # band isolates pattern-amplitude uncertainty specifically.
                if LOYO_BAND_Z is not None and "pc_global_high" in loyo_result:
                    pc_high_series = pd.Series(loyo_result["pc_global_high"], index=sst_time)
                    pc_low_series = pd.Series(loyo_result["pc_global_low"], index=sst_time)
                    _, implied_cum_high = build_implied_cumulative(pc_high_series, original_tendency, fit_loyo)
                    _, implied_cum_low = build_implied_cumulative(pc_low_series, original_tendency, fit_loyo)
                    # fill_between doesn't care which of the two is bigger,
                    # but sort anyway so a sign flip somewhere doesn't
                    # silently invert the shading.
                    lower = pd.concat([implied_cum_high, implied_cum_low], axis=1).min(axis=1)
                    upper = pd.concat([implied_cum_high, implied_cum_low], axis=1).max(axis=1)
                    loyo_band_global[threshold] = (lower, upper)
                    cumulative_series_by_col[f"{ddt_col}_implied_cum_loyocv_high"] = implied_cum_high
                    cumulative_series_by_col[f"{ddt_col}_implied_cum_loyocv_low"] = implied_cum_low

                    pc_high_t_series = pd.Series(loyo_result["pc_tropical_high"], index=sst_time)
                    pc_low_t_series = pd.Series(loyo_result["pc_tropical_low"], index=sst_time)
                    _, implied_cum_high_t = build_implied_cumulative(pc_high_t_series, original_tendency, fit_loyo_tropical)
                    _, implied_cum_low_t = build_implied_cumulative(pc_low_t_series, original_tendency, fit_loyo_tropical)
                    lower_t = pd.concat([implied_cum_high_t, implied_cum_low_t], axis=1).min(axis=1)
                    upper_t = pd.concat([implied_cum_high_t, implied_cum_low_t], axis=1).max(axis=1)
                    loyo_band_tropical[threshold] = (lower_t, upper_t)
                    cumulative_series_by_col[f"{ddt_col}_implied_cum_loyocv_tropical_high"] = implied_cum_high_t
                    cumulative_series_by_col[f"{ddt_col}_implied_cum_loyocv_tropical_low"] = implied_cum_low_t

                # --- TREND-RETAINED PATTERN DIAGNOSIS variant, LOYO pass
                # (see RUN_TREND_RETAINED_PATTERN_VARIANT's own CONFIG
                # comment): same idea as the in-sample trend-retained-
                # pattern block above, but leave-one-year-out cross-
                # validated like the rest of this section. Cached under a
                # region tag with "_trendretained" appended so this doesn't
                # collide with the detrended-pattern LOYO cache above, which
                # is keyed on region_code + threshold alone. The tropical
                # half of the pass is skipped (tropical_mask=None) unless
                # RUN_TREND_VARIANTS_TROPICAL is on; a cache from before
                # that option existed has no tropical PC and is recomputed.
                if RUN_TREND_RETAINED_PATTERN_VARIANT:
                    loyo_cache_key_tr = _loyo_cache_key(
                        predictor_std_trendretained, MONTH_WINDOW_RADIUS, LOYO_BUFFER_YEARS, LOYO_BAND_Z
                    )
                    region_tag_tr = f"{region_code}_trendretained"
                    loyo_result_tr = (
                        load_loyo_cache(region_tag_tr, threshold, loyo_cache_key_tr) if USE_LOYO_CACHE else None
                    )
                    if (loyo_result_tr is not None and RUN_TREND_VARIANTS_TROPICAL
                            and not np.isfinite(np.asarray(loyo_result_tr.get("pc_tropical", np.nan))).any()):
                        print(f"    Cached trend-retained-pattern LOYO result for {ddt_col} has no tropical "
                              f"PC (written before RUN_TREND_VARIANTS_TROPICAL existed); recomputing.")
                        loyo_result_tr = None
                    if loyo_result_tr is not None:
                        print(f"    Loaded cached leave-one-year-out cross-validation (trend-retained "
                              f"pattern) for {ddt_col} from {_loyo_cache_path(region_tag_tr, threshold)}")
                    else:
                        print(f"    Running leave-one-year-out cross-validation (trend-retained pattern) "
                              f"for {ddt_col}...")
                        loyo_result_tr = project_onto_monthly_patterns_loyo(
                            predictor_std_trendretained, sst_anom_2d, sst_anom_2d_projection, sst_time,
                            tropical_mask=tropical_mask_flat if RUN_TREND_VARIANTS_TROPICAL else None,
                            progress_label=f"{region_code} >{threshold}°C (trend-retained pattern)",
                            progress_every=20,
                        )
                        cache_path_tr = save_loyo_cache(region_tag_tr, threshold, loyo_cache_key_tr, loyo_result_tr)
                        print(f"    Cached trend-retained-pattern leave-one-year-out results to {cache_path_tr}")

                    pc_tr_loyo_series = pd.Series(
                        loyo_result_tr["pc_global"], index=sst_time, name=f"PC_trendpattern_loyo_{ddt_col}"
                    )
                    fit_tr_loyo = regress_timeseries_with_autocorr_pvalue(pc_tr_loyo_series, original_tendency)
                    skill_trendretained_loyo[threshold] = fit_tr_loyo
                    print(f"    -> out-of-sample (LOYO) trend-retained-pattern diagnosis explains "
                          f"{fit_tr_loyo['r2'] * 100:.1f}% of the variance in the real WWV tendency "
                          f"(r={fit_tr_loyo['r']:+.3f}, p={fit_tr_loyo['pvalue']:.2e}, "
                          f"autocorr-adj p={fit_tr_loyo['pvalue_autocorr_adj']:.2e}, n={fit_tr_loyo['n']}, "
                          f"n_eff={fit_tr_loyo['n_eff']:.0f})")
                    actual_cum_tr_loyo, implied_cum_tr_loyo = build_implied_cumulative(
                        pc_tr_loyo_series, original_tendency, fit_tr_loyo
                    )
                    cumulative_by_threshold_trendretained_loyo[threshold] = (actual_cum_tr_loyo, implied_cum_tr_loyo)
                    cumulative_series_by_col[f"{ddt_col}_actual_cum_trend_pattern_loyocv"] = actual_cum_tr_loyo
                    cumulative_series_by_col[f"{ddt_col}_implied_cum_trend_pattern_loyocv"] = implied_cum_tr_loyo

                    summary_rows.append({
                        "region": region_code, "threshold_C": threshold, "domain": "global_trend_pattern",
                        "method": "loyo_cv", "r2": fit_tr_loyo["r2"], "r": fit_tr_loyo["r"],
                        "slope": fit_tr_loyo["slope"], "intercept": fit_tr_loyo["intercept"],
                        "pvalue": fit_tr_loyo["pvalue"], "pvalue_autocorr_adj": fit_tr_loyo["pvalue_autocorr_adj"],
                        "n": fit_tr_loyo["n"], "n_eff": fit_tr_loyo["n_eff"],
                    })

                    if RUN_TREND_VARIANTS_TROPICAL:
                        pc_tr_loyo_trop_series = pd.Series(
                            loyo_result_tr["pc_tropical"], index=sst_time,
                            name=f"PC_trendpattern_loyo_tropical_{ddt_col}",
                        )
                        fit_tr_loyo_trop = regress_timeseries_with_autocorr_pvalue(
                            pc_tr_loyo_trop_series, original_tendency
                        )
                        skill_trendretained_loyo_tropical[threshold] = fit_tr_loyo_trop
                        print(f"    -> out-of-sample (LOYO) tropical-only trend-retained-pattern diagnosis "
                              f"explains {fit_tr_loyo_trop['r2'] * 100:.1f}% of the variance "
                              f"(r={fit_tr_loyo_trop['r']:+.3f}, p={fit_tr_loyo_trop['pvalue']:.2e}, "
                              f"autocorr-adj p={fit_tr_loyo_trop['pvalue_autocorr_adj']:.2e}, "
                              f"n={fit_tr_loyo_trop['n']}, n_eff={fit_tr_loyo_trop['n_eff']:.0f})")
                        actual_cum_tr_loyo_t, implied_cum_tr_loyo_t = build_implied_cumulative(
                            pc_tr_loyo_trop_series, original_tendency, fit_tr_loyo_trop
                        )
                        cumulative_by_threshold_trendretained_loyo_tropical[threshold] = (
                            actual_cum_tr_loyo_t, implied_cum_tr_loyo_t
                        )
                        cumulative_series_by_col[
                            f"{ddt_col}_actual_cum_trend_pattern_loyocv_tropical"] = actual_cum_tr_loyo_t
                        cumulative_series_by_col[
                            f"{ddt_col}_implied_cum_trend_pattern_loyocv_tropical"] = implied_cum_tr_loyo_t
                        summary_rows.append({
                            "region": region_code, "threshold_C": threshold,
                            "domain": "tropical_trend_pattern", "method": "loyo_cv",
                            "r2": fit_tr_loyo_trop["r2"], "r": fit_tr_loyo_trop["r"],
                            "slope": fit_tr_loyo_trop["slope"], "intercept": fit_tr_loyo_trop["intercept"],
                            "pvalue": fit_tr_loyo_trop["pvalue"],
                            "pvalue_autocorr_adj": fit_tr_loyo_trop["pvalue_autocorr_adj"],
                            "n": fit_tr_loyo_trop["n"], "n_eff": fit_tr_loyo_trop["n_eff"],
                        })

                # --- SST-TREND-RETAINED PATTERN DIAGNOSIS variant, LOYO
                # pass (see RUN_SST_TREND_RETAINED_PATTERN_VARIANT's own
                # CONFIG comment). Diagnosis field:
                # sst_anom_2d_sst_trend_retained (SST's own trend NOT
                # removed); projection field: the SAME
                # sst_anom_2d_projection as every other LOYO pass in this
                # script. Cached under its own "_ssttrendretained" region
                # tag so it can't collide with either the plain detrended-
                # pattern LOYO cache or the (WWV-only) trend-retained-
                # pattern LOYO cache above. Tropical half handled as in the
                # WWV-trend-retained block above (RUN_TREND_VARIANTS_TROPICAL).
                if RUN_SST_TREND_RETAINED_PATTERN_VARIANT:
                    loyo_cache_key_sst_tr = _loyo_cache_key(
                        predictor_std_realtendency, MONTH_WINDOW_RADIUS, LOYO_BUFFER_YEARS, LOYO_BAND_Z
                    )
                    region_tag_sst_tr = f"{region_code}_ssttrendretained"
                    loyo_result_sst_tr = (
                        load_loyo_cache(region_tag_sst_tr, threshold, loyo_cache_key_sst_tr)
                        if USE_LOYO_CACHE else None
                    )
                    if (loyo_result_sst_tr is not None and RUN_TREND_VARIANTS_TROPICAL
                            and not np.isfinite(np.asarray(loyo_result_sst_tr.get("pc_tropical", np.nan))).any()):
                        print(f"    Cached SST-trend-retained-pattern LOYO result for {ddt_col} has no "
                              f"tropical PC (written before RUN_TREND_VARIANTS_TROPICAL existed); recomputing.")
                        loyo_result_sst_tr = None
                    if loyo_result_sst_tr is not None:
                        print(f"    Loaded cached leave-one-year-out cross-validation (SST-trend-"
                              f"retained pattern) for {ddt_col} from "
                              f"{_loyo_cache_path(region_tag_sst_tr, threshold)}")
                    else:
                        print(f"    Running leave-one-year-out cross-validation (SST-trend-retained "
                              f"pattern) for {ddt_col}...")
                        loyo_result_sst_tr = project_onto_monthly_patterns_loyo(
                            predictor_std_realtendency, sst_anom_2d_sst_trend_retained,
                            sst_anom_2d_projection, sst_time,
                            tropical_mask=tropical_mask_flat if RUN_TREND_VARIANTS_TROPICAL else None,
                            progress_label=f"{region_code} >{threshold}°C (SST-trend-retained pattern)",
                            progress_every=20,
                        )
                        cache_path_sst_tr = save_loyo_cache(
                            region_tag_sst_tr, threshold, loyo_cache_key_sst_tr, loyo_result_sst_tr
                        )
                        print(f"    Cached SST-trend-retained-pattern leave-one-year-out results to "
                              f"{cache_path_sst_tr}")

                    pc_sst_tr_loyo_series = pd.Series(
                        loyo_result_sst_tr["pc_global"], index=sst_time,
                        name=f"PC_ssttrendpattern_loyo_{ddt_col}",
                    )
                    fit_sst_tr_loyo = regress_timeseries_with_autocorr_pvalue(
                        pc_sst_tr_loyo_series, original_tendency
                    )
                    skill_ssttrendretained_loyo[threshold] = fit_sst_tr_loyo
                    print(f"    -> out-of-sample (LOYO) SST-trend-retained-pattern diagnosis explains "
                          f"{fit_sst_tr_loyo['r2'] * 100:.1f}% of the variance in the real WWV tendency "
                          f"(r={fit_sst_tr_loyo['r']:+.3f}, p={fit_sst_tr_loyo['pvalue']:.2e}, "
                          f"autocorr-adj p={fit_sst_tr_loyo['pvalue_autocorr_adj']:.2e}, n={fit_sst_tr_loyo['n']}, "
                          f"n_eff={fit_sst_tr_loyo['n_eff']:.0f})")
                    actual_cum_sst_tr_loyo, implied_cum_sst_tr_loyo = build_implied_cumulative(
                        pc_sst_tr_loyo_series, original_tendency, fit_sst_tr_loyo
                    )
                    cumulative_by_threshold_ssttrendretained_loyo[threshold] = (
                        actual_cum_sst_tr_loyo, implied_cum_sst_tr_loyo
                    )
                    cumulative_series_by_col[
                        f"{ddt_col}_actual_cum_sst_trend_pattern_loyocv"
                    ] = actual_cum_sst_tr_loyo
                    cumulative_series_by_col[
                        f"{ddt_col}_implied_cum_sst_trend_pattern_loyocv"
                    ] = implied_cum_sst_tr_loyo

                    summary_rows.append({
                        "region": region_code, "threshold_C": threshold, "domain": "global_sst_trend_pattern",
                        "method": "loyo_cv", "r2": fit_sst_tr_loyo["r2"], "r": fit_sst_tr_loyo["r"],
                        "slope": fit_sst_tr_loyo["slope"], "intercept": fit_sst_tr_loyo["intercept"],
                        "pvalue": fit_sst_tr_loyo["pvalue"],
                        "pvalue_autocorr_adj": fit_sst_tr_loyo["pvalue_autocorr_adj"],
                        "n": fit_sst_tr_loyo["n"], "n_eff": fit_sst_tr_loyo["n_eff"],
                    })

                    if RUN_TREND_VARIANTS_TROPICAL:
                        pc_sst_tr_loyo_trop_series = pd.Series(
                            loyo_result_sst_tr["pc_tropical"], index=sst_time,
                            name=f"PC_ssttrendpattern_loyo_tropical_{ddt_col}",
                        )
                        fit_sst_tr_loyo_trop = regress_timeseries_with_autocorr_pvalue(
                            pc_sst_tr_loyo_trop_series, original_tendency
                        )
                        skill_ssttrendretained_loyo_tropical[threshold] = fit_sst_tr_loyo_trop
                        print(f"    -> out-of-sample (LOYO) tropical-only SST-trend-retained-pattern "
                              f"diagnosis explains {fit_sst_tr_loyo_trop['r2'] * 100:.1f}% of the variance "
                              f"(r={fit_sst_tr_loyo_trop['r']:+.3f}, p={fit_sst_tr_loyo_trop['pvalue']:.2e}, "
                              f"autocorr-adj p={fit_sst_tr_loyo_trop['pvalue_autocorr_adj']:.2e}, "
                              f"n={fit_sst_tr_loyo_trop['n']}, n_eff={fit_sst_tr_loyo_trop['n_eff']:.0f})")
                        actual_cum_sst_tr_loyo_t, implied_cum_sst_tr_loyo_t = build_implied_cumulative(
                            pc_sst_tr_loyo_trop_series, original_tendency, fit_sst_tr_loyo_trop
                        )
                        cumulative_by_threshold_ssttrendretained_loyo_tropical[threshold] = (
                            actual_cum_sst_tr_loyo_t, implied_cum_sst_tr_loyo_t
                        )
                        cumulative_series_by_col[
                            f"{ddt_col}_actual_cum_sst_trend_pattern_loyocv_tropical"] = actual_cum_sst_tr_loyo_t
                        cumulative_series_by_col[
                            f"{ddt_col}_implied_cum_sst_trend_pattern_loyocv_tropical"] = implied_cum_sst_tr_loyo_t
                        summary_rows.append({
                            "region": region_code, "threshold_C": threshold,
                            "domain": "tropical_sst_trend_pattern", "method": "loyo_cv",
                            "r2": fit_sst_tr_loyo_trop["r2"], "r": fit_sst_tr_loyo_trop["r"],
                            "slope": fit_sst_tr_loyo_trop["slope"], "intercept": fit_sst_tr_loyo_trop["intercept"],
                            "pvalue": fit_sst_tr_loyo_trop["pvalue"],
                            "pvalue_autocorr_adj": fit_sst_tr_loyo_trop["pvalue_autocorr_adj"],
                            "n": fit_sst_tr_loyo_trop["n"], "n_eff": fit_sst_tr_loyo_trop["n_eff"],
                        })

            # --- Curve-similarity significance test (see module docstring's
            # CURVE-SIMILARITY SIGNIFICANCE TEST section): could an index
            # with no real relationship to WWV, but the same power spectrum
            # as the real detrended predictor, have been pattern-matched
            # against this SST field and explained the real WWV tendency
            # about this well by chance? Needs a full regression_map()
            # re-diagnosis per surrogate draw, so this costs roughly as much
            # as the SST-year bootstrap above. ---
            if RUN_DIVERGENCE_TEST:
                print(f"    Running {DIVERGENCE_N_BOOTSTRAP}-draw phase-randomization "
                      f"curve-similarity test for {ddt_col} (global + tropical share "
                      "each draw's diagnosed pattern)...")
                div_result = bootstrap_phase_randomization_divergence(
                    predictor_std, tendency_detrended, pc_series, pc_tropical_series,
                    original_tendency, fit, fit_tropical, sst_anom_2d, sst_anom_2d_projection,
                    sst_time, tropical_mask_flat,
                    progress_label=f"{region_code} >{threshold}°C", progress_every=200,
                )
                div_global = div_result["global"]
                div_tropical = div_result["tropical"]

                lower_g = implied_cum.reindex(div_global["common_index"]) + np.percentile(
                    div_global["divergence_null"], 2.5, axis=0
                )
                upper_g = implied_cum.reindex(div_global["common_index"]) + np.percentile(
                    div_global["divergence_null"], 97.5, axis=0
                )
                divergence_ci_global[threshold] = (lower_g, upper_g)
                divergence_p_global[threshold] = div_global["p_value"]

                lower_t = implied_cum_t.reindex(div_tropical["common_index"]) + np.percentile(
                    div_tropical["divergence_null"], 2.5, axis=0
                )
                upper_t = implied_cum_t.reindex(div_tropical["common_index"]) + np.percentile(
                    div_tropical["divergence_null"], 97.5, axis=0
                )
                divergence_ci_tropical[threshold] = (lower_t, upper_t)
                divergence_p_tropical[threshold] = div_tropical["p_value"]

                summary_div_g = summarize_divergence(div_global)
                summary_div_t = summarize_divergence(div_tropical)
                print(f"    -> curve-similarity test: global no-relationship p={summary_div_g['p_value']:.3f} "
                      f"(max|div| actual={summary_div_g['max_abs_divergence_actual']:.2f} vs. null 95th pct="
                      f"{summary_div_g['max_abs_divergence_null_95pct']:.2f}); tropical no-relationship p="
                      f"{summary_div_t['p_value']:.3f} (max|div| actual="
                      f"{summary_div_t['max_abs_divergence_actual']:.2f} vs. null 95th pct="
                      f"{summary_div_t['max_abs_divergence_null_95pct']:.2f})")

                divergence_rows.append({
                    "region": region_code, "threshold_C": threshold, "domain": "global",
                    **summary_div_g,
                })
                divergence_rows.append({
                    "region": region_code, "threshold_C": threshold, "domain": "tropical",
                    **summary_div_t,
                })

            # Stash what the bootstrap needs -- the same detrended/
            # standardized predictor and real undetrended tendency used
            # above, nothing recomputed differently.
            predictor_std_by_threshold[threshold] = predictor_std
            original_tendency_by_threshold[threshold] = original_tendency

        # --- Year-block bootstrap null test (see module docstring's
        # BOOTSTRAP SIGNIFICANCE TEST section): is this region's predictive
        # skill better than scrambled-year SST could produce by chance?
        # Shares N_BOOTSTRAP surrogate SST draws across every threshold in
        # this region. ---
        null_ci_global, null_ci_tropical = {}, {}
        bootstrap_p_global, bootstrap_p_tropical = {}, {}
        if RUN_BOOTSTRAP_TEST:
            cache_key = _bootstrap_cache_key(
                predictor_std_by_threshold, original_tendency_by_threshold, N_BOOTSTRAP, BOOTSTRAP_SEED
            )
            boot_results = (
                load_bootstrap_cache(region_code, cache_key) if USE_BOOTSTRAP_CACHE else None
            )
            if boot_results is not None:
                print(f"  Loaded cached {N_BOOTSTRAP}-draw bootstrap results for {region_code} "
                      f"from {_bootstrap_cache_path(region_code)} (WWV data, N_BOOTSTRAP, and "
                      "BOOTSTRAP_SEED all match what's cached -- delete that file, or change one "
                      "of those, to force a re-run)")
            else:
                print(f"  Running {N_BOOTSTRAP}-draw year-block bootstrap null test for "
                      f"{region_code} ({len(thresholds)} thresholds share each draw)...")
                boot_results = run_bootstrap_significance(
                    predictor_std_by_threshold, original_tendency_by_threshold,
                    sst_anom_2d, sst_anom_2d_projection, sst_time, tropical_mask_flat,
                    progress_label=region_code,
                )
                cache_path = save_bootstrap_cache(region_code, cache_key, boot_results)
                print(f"  Cached bootstrap results to {cache_path} for reuse next run")
            for threshold in thresholds:
                boot = boot_results[threshold]
                summary_g = summarize_bootstrap(skill[threshold]["r2"], boot["r2_null_global"])
                summary_t = summarize_bootstrap(skill_tropical[threshold]["r2"], boot["r2_null_tropical"])
                print(f"    >{threshold}°C: global bootstrap p={summary_g['p_value']:.4f} "
                      f"(null r² 95th pct={summary_g['r2_null_95pct']*100:.1f}% vs. actual "
                      f"{skill[threshold]['r2']*100:.1f}%); tropical bootstrap p={summary_t['p_value']:.4f} "
                      f"(null r² 95th pct={summary_t['r2_null_95pct']*100:.1f}% vs. actual "
                      f"{skill_tropical[threshold]['r2']*100:.1f}%)")

                lower_g, upper_g = np.percentile(boot["implied_cum_null_global"], [2.5, 97.5], axis=0)
                lower_t, upper_t = np.percentile(boot["implied_cum_null_tropical"], [2.5, 97.5], axis=0)
                null_ci_global[threshold] = (
                    pd.Series(lower_g, index=boot["common_index"]),
                    pd.Series(upper_g, index=boot["common_index"]),
                )
                null_ci_tropical[threshold] = (
                    pd.Series(lower_t, index=boot["common_index"]),
                    pd.Series(upper_t, index=boot["common_index"]),
                )
                bootstrap_p_global[threshold] = summary_g["p_value"]
                bootstrap_p_tropical[threshold] = summary_t["p_value"]

                bootstrap_rows.append({
                    "region": region_code, "threshold_C": threshold, "domain": "global",
                    "r2_actual": skill[threshold]["r2"], "bootstrap_pvalue": summary_g["p_value"],
                    "r2_null_median": summary_g["r2_null_median"], "r2_null_95pct": summary_g["r2_null_95pct"],
                    "n_bootstrap": summary_g["n_bootstrap"],
                })
                bootstrap_rows.append({
                    "region": region_code, "threshold_C": threshold, "domain": "tropical",
                    "r2_actual": skill_tropical[threshold]["r2"], "bootstrap_pvalue": summary_t["p_value"],
                    "r2_null_median": summary_t["r2_null_median"], "r2_null_95pct": summary_t["r2_null_95pct"],
                    "n_bootstrap": summary_t["n_bootstrap"],
                })

        if PLOT_SST_PATTERN_MAPS:
            # Shared color scale across every threshold AND month within a
            # region, robust to outliers, so all the monthly panels (across
            # every threshold's figure) are visually comparable.
            all_slopes = np.concatenate([
                month_map[~np.isnan(month_map)].ravel()
                for by_month in slope_by_month_2d.values()
                for month_map in by_month.values()
            ])
            vmax = np.nanpercentile(np.abs(all_slopes), 99) if all_slopes.size else 1.0
            vmax = max(vmax, 1e-6)

            for threshold in sorted(slope_by_month_2d.keys()):
                out_path = plot_region_regression_by_month(
                    lon, lat, slope_by_month_2d[threshold], pvalue_by_month_2d[threshold],
                    region_code, threshold, OUTPUT_DIR, vmax,
                )
                print(f"  wrote {out_path}")

            # --- TREND-RETAINED PATTERN DIAGNOSIS variant: the actual SST
            # pattern maps (see RUN_TREND_RETAINED_PATTERN_VARIANT's own CONFIG
            # comment) -- diagnosed against the REAL, undetrended WWV tendency,
            # so these are the maps that show the SST configuration associated
            # with the trend-retaining tendency, not just its reconstructed
            # cumulative curve. Own color scale (this predictand's regression
            # coefficients aren't necessarily on the same scale as the
            # detrended-pattern pathway's above) and own filename_suffix/
            # predictand_qualifier so this never overwrites the detrended-
            # pattern pathway's own regression-by-month figure at the same
            # region/threshold. ---
            if slope_by_month_2d_trendretained:
                all_slopes_tr = np.concatenate([
                    month_map[~np.isnan(month_map)].ravel()
                    for by_month in slope_by_month_2d_trendretained.values()
                    for month_map in by_month.values()
                ])
                vmax_tr = np.nanpercentile(np.abs(all_slopes_tr), 99) if all_slopes_tr.size else 1.0
                vmax_tr = max(vmax_tr, 1e-6)

                for threshold in sorted(slope_by_month_2d_trendretained.keys()):
                    out_path = plot_region_regression_by_month(
                        lon, lat, slope_by_month_2d_trendretained[threshold],
                        pvalue_by_month_2d_trendretained[threshold],
                        region_code, threshold, OUTPUT_DIR, vmax_tr,
                        predictand_qualifier="Real (undetrended)",
                        filename_suffix="_trend_pattern",
                    )
                    print(f"  wrote {out_path}")

            # --- SST-TREND-RETAINED PATTERN DIAGNOSIS variant: the actual SST
            # pattern maps (see RUN_SST_TREND_RETAINED_PATTERN_VARIANT's own
            # CONFIG comment) -- diagnosed against an SST field that has NOT
            # had its own long-term trend removed (only its seasonal cycle),
            # paired with the real undetrended WWV tendency, so these are the
            # maps that actually have SST-trend-correlated structure available
            # to show, unlike the detrended-pattern pathway's own sst_anom_2d
            # (already trend-filtered) or the plain TREND-RETAINED PATTERN
            # DIAGNOSIS variant just above (same trend-filtered SST field,
            # only the WWV side retained its trend). Own color scale and own
            # filename_suffix/predictand_qualifier, same reasoning as above. ---
            if slope_by_month_2d_ssttrendretained:
                all_slopes_sst_tr = np.concatenate([
                    month_map[~np.isnan(month_map)].ravel()
                    for by_month in slope_by_month_2d_ssttrendretained.values()
                    for month_map in by_month.values()
                ])
                vmax_sst_tr = np.nanpercentile(np.abs(all_slopes_sst_tr), 99) if all_slopes_sst_tr.size else 1.0
                vmax_sst_tr = max(vmax_sst_tr, 1e-6)

                for threshold in sorted(slope_by_month_2d_ssttrendretained.keys()):
                    out_path = plot_region_regression_by_month(
                        lon, lat, slope_by_month_2d_ssttrendretained[threshold],
                        pvalue_by_month_2d_ssttrendretained[threshold],
                        region_code, threshold, OUTPUT_DIR, vmax_sst_tr,
                        predictand_qualifier="Real (undetrended), SST trend retained",
                        filename_suffix="_sst_trend_pattern",
                    )
                    print(f"  wrote {out_path}")

        if PLOT_IN_SAMPLE_CUMULATIVE and RUN_DETRENDED_TENDENCY_PATTERN_FIGURES:
            out_path = plot_region_cumulative(
                cumulative_by_threshold, skill, region_code, OUTPUT_DIR,
                divergence_ci_by_threshold=divergence_ci_global or None,
                divergence_p_by_threshold=divergence_p_global or None,
            )
            print(f"  wrote {out_path}")

            out_path = plot_region_cumulative(
                cumulative_by_threshold_tropical, skill_tropical, region_code, OUTPUT_DIR,
                domain_label="Tropical SST (23°S-23°N) only", filename_suffix="_tropical",
                divergence_ci_by_threshold=divergence_ci_tropical or None,
                divergence_p_by_threshold=divergence_p_tropical or None,
            )
            print(f"  wrote {out_path}")

        if skill_loyo and RUN_DETRENDED_TENDENCY_PATTERN_FIGURES:
            out_path = plot_region_cumulative(
                cumulative_by_threshold_loyo, skill_loyo, region_code, OUTPUT_DIR,
                domain_label="Global SST (leave-one-year-out cross-validated)",
                filename_suffix="_loyocv",
                band_by_threshold=loyo_band_global or None,
            )
            print(f"  wrote {out_path}")

        if skill_loyo_tropical and RUN_DETRENDED_TENDENCY_PATTERN_FIGURES:
            out_path = plot_region_cumulative(
                cumulative_by_threshold_loyo_tropical, skill_loyo_tropical, region_code, OUTPUT_DIR,
                domain_label="Tropical SST (23°S-23°N), leave-one-year-out cross-validated",
                filename_suffix="_loyocv_tropical",
                band_by_threshold=loyo_band_tropical or None,
            )
            print(f"  wrote {out_path}")

        if skill_trendretained and PLOT_IN_SAMPLE_CUMULATIVE:
            out_path = plot_region_cumulative(
                cumulative_by_threshold_trendretained, skill_trendretained, region_code, OUTPUT_DIR,
                domain_label="Global SST (trend-retained pattern diagnosis)",
                filename_suffix="_trend_pattern",
            )
            print(f"  wrote {out_path}")

        if skill_trendretained_tropical and PLOT_IN_SAMPLE_CUMULATIVE:
            out_path = plot_region_cumulative(
                cumulative_by_threshold_trendretained_tropical, skill_trendretained_tropical,
                region_code, OUTPUT_DIR,
                domain_label="Tropical SST (23°S-23°N) only (trend-retained pattern diagnosis)",
                filename_suffix="_trend_pattern_tropical",
            )
            print(f"  wrote {out_path}")

        if skill_trendretained_loyo_tropical:
            out_path = plot_region_cumulative(
                cumulative_by_threshold_trendretained_loyo_tropical, skill_trendretained_loyo_tropical,
                region_code, OUTPUT_DIR,
                domain_label="Tropical SST (23°S-23°N) only (trend-retained pattern diagnosis, "
                              "leave-one-year-out cross-validated)",
                filename_suffix="_trend_pattern_loyocv_tropical",
            )
            print(f"  wrote {out_path}")

        if skill_trendretained_loyo:
            out_path = plot_region_cumulative(
                cumulative_by_threshold_trendretained_loyo, skill_trendretained_loyo, region_code, OUTPUT_DIR,
                domain_label="Global SST (trend-retained pattern diagnosis, "
                              "leave-one-year-out cross-validated)",
                filename_suffix="_trend_pattern_loyocv",
            )
            print(f"  wrote {out_path}")

        if skill_ssttrendretained and PLOT_IN_SAMPLE_CUMULATIVE:
            out_path = plot_region_cumulative(
                cumulative_by_threshold_ssttrendretained, skill_ssttrendretained, region_code, OUTPUT_DIR,
                domain_label="Global SST (trend retained, real WWV tendency)",
                filename_suffix="_sst_trend_pattern",
            )
            print(f"  wrote {out_path}")

        if skill_ssttrendretained_tropical and PLOT_IN_SAMPLE_CUMULATIVE:
            out_path = plot_region_cumulative(
                cumulative_by_threshold_ssttrendretained_tropical, skill_ssttrendretained_tropical,
                region_code, OUTPUT_DIR,
                domain_label="Tropical SST (23°S-23°N) only (trend retained, real WWV tendency)",
                filename_suffix="_sst_trend_pattern_tropical",
            )
            print(f"  wrote {out_path}")

        if skill_ssttrendretained_loyo_tropical:
            out_path = plot_region_cumulative(
                cumulative_by_threshold_ssttrendretained_loyo_tropical, skill_ssttrendretained_loyo_tropical,
                region_code, OUTPUT_DIR,
                domain_label="Tropical SST (23°S-23°N) only (trend retained, real WWV tendency, "
                              "leave-one-year-out cross-validated)",
                filename_suffix="_sst_trend_pattern_loyocv_tropical",
            )
            print(f"  wrote {out_path}")

        if skill_ssttrendretained_loyo:
            out_path = plot_region_cumulative(
                cumulative_by_threshold_ssttrendretained_loyo, skill_ssttrendretained_loyo, region_code, OUTPUT_DIR,
                domain_label="Global SST (trend retained, real WWV tendency, "
                              "leave-one-year-out cross-validated)",
                filename_suffix="_sst_trend_pattern_loyocv",
            )
            print(f"  wrote {out_path}")

        if comparison_by_threshold:
            out_path = plot_index_comparison(comparison_by_threshold, region_code, OUTPUT_DIR)
            print(f"  wrote {out_path}")
        if comparison_by_threshold_tropical:
            out_path = plot_index_comparison(
                comparison_by_threshold_tropical, region_code, OUTPUT_DIR,
                domain_label="Tropical SST (23°S-23°N) only", filename_suffix="_tropical",
            )
            print(f"  wrote {out_path}")

    OUTPUT_DIR.mkdir(parents=True, exist_ok=True)
    summary_path = OUTPUT_DIR / abbreviate_filename("ersst_pattern_variance_explained.csv")
    pd.DataFrame(summary_rows).to_csv(summary_path, index=False)
    print(f"\nWrote variance-explained summary to {summary_path}")

    cumulative_csv_path = OUTPUT_DIR / abbreviate_filename("ersst_cumulative_reconstruction.csv")
    pd.DataFrame(cumulative_series_by_col).to_csv(cumulative_csv_path)
    print(f"Wrote actual-vs-implied cumulative series to {cumulative_csv_path}")

    pc_series_path = OUTPUT_DIR / PC_SERIES_CSV_NAME
    pd.DataFrame(pc_series_by_col).to_csv(pc_series_path)
    print(f"Wrote raw (non-cumulative) PC(t) projection series to {pc_series_path} "
          f"(for reuse by e.g. sst_solar_combined_wwv_regression.py)")

    if bootstrap_rows:
        bootstrap_path = OUTPUT_DIR / abbreviate_filename("ersst_bootstrap_significance.csv")
        pd.DataFrame(bootstrap_rows).to_csv(bootstrap_path, index=False)
        print(f"Wrote year-block bootstrap significance results to {bootstrap_path}")

    if divergence_rows:
        divergence_path = OUTPUT_DIR / abbreviate_filename("ersst_curve_similarity_significance.csv")
        pd.DataFrame(divergence_rows).to_csv(divergence_path, index=False)
        print(f"Wrote actual-vs-implied curve-similarity test results to {divergence_path}")

    if index_comparison_rows:
        index_comparison_path = OUTPUT_DIR / abbreviate_filename("ersst_pc_vs_climate_indices.csv")
        pd.DataFrame(index_comparison_rows).to_csv(index_comparison_path, index=False)
        print(f"Wrote PC-vs-ENSO/PDO lag-correlation results to {index_comparison_path}")

    print(f"\nDone. Not sure which map is cleanest yet -- inspect all "
          f"{sum(len(t) for t in by_region.values())} panels in {OUTPUT_DIR.resolve()} "
          "and pick whichever region/threshold shows the tightest tropical pattern "
          "and highest variance explained for the paper.")


if __name__ == "__main__":
    main()
