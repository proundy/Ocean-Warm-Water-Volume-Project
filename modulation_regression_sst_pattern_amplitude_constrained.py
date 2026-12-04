"""
modulation_regression_sst_pattern_amplitude_constrained.py

A FORK of modulation_regression_sst_pattern.py (copy everything below this
section applies to both -- only what's DIFFERENT here is documented in
this top section). Same inputs, same underlying covariance/variance
polynomial FITS (modulation_regression_map_by_month() is untouched) --
the only thing this fork changes is how a fitted pattern gets EVALUATED
into a slope map / projected PC(t), via a new AMPLITUDE-CONSTRAINED
reconstruction. Kept as a separate file, not a flag on the original,
so the original (already delivered, already validated) pathway stays
exactly as it was.

WHY THIS FORK EXISTS
------------------
Comparing cumulative reconstructions built the original way, the
modulated pathway integrates net-negative ("cooling"/reduced-WWV-buildup)
more often than the static, intercept-included results this replaced
used to. Two explanations were discussed: (1) dropping the intercept
(see build_implied_cumulative()'s TREND-BY-CONSTRUCTION CAVEAT in the
main script -- removes a near-guaranteed positive-trend-matching floor,
pipeline-wide, nothing to do with modulation specifically), and (2) a
mechanism specific to modulation regression: the covariance pattern
cov(t,x) is fit INDEPENDENTLY per grid cell (a separate quadratic-in-time
OLS per cell -- see _fit_quadratic_in_time_2d()), so nothing constrains
its AGGREGATE spatial amplitude at any given t to track variance(t) the
way the model's own slope(t,x)=cov(t,x)/variance(t) implicitly assumes
it should. If that aggregate amplitude wanders for reasons that are
mostly estimation noise (plausible: many correlated, individually modest
per-cell fits, all drawing on the same handful of ENSO events), the
projection formula PC(t)=variance(t)*N(t)/D(t) ends up weighting
different months by however strong the independently-fit pattern
happened to come out that month -- NOT purely by variance(t), the one
quantity here that was deliberately, carefully estimated (log-quadratic
fit + Duan smearing correction). That's a plausible, UNVERIFIED source of
spurious directional drift in the cumulative integral, separate from the
intercept question, and the physically important thing to settle:
whether the "cooling" episodes are a real ENSO-driven signal partially
offsetting the climate-change trend (interesting, worth publishing), or
an artifact of this uncontrolled-amplitude mechanism (needs mitigating).

THE FIX: AMPLITUDE-CONSTRAINED RECONSTRUCTION
------------------
At evaluation time (not fit time), decompose the raw, independently-fit
covariance pattern into SHAPE and AMPLITUDE:

    raw_shape(t,x) = cov_raw(t,x) / s_raw(t)

where s_raw(t) is cov_raw(t,.)'s own area-weighted spatial standard
deviation at that t (see _spatial_std_weighted()) -- raw_shape(t,x) is
unit-spatial-variance by construction, and carries ONLY the pattern's
spatial STRUCTURE (which regions favor WWV build-up vs draw-down), not
its overall strength that month. The AMPLITUDE-CONSTRAINED covariance
pattern is then reconstructed as

    cov_constrained(t,x) = raw_shape(t,x) * variance(t)^2

(the square matters: slope = cov/variance, so this makes the resulting
SLOPE pattern's own amplitude scale exactly proportional to variance(t)
-- see _apply_amplitude_constraint()'s docstring for the full derivation
and a worked toy-case check that this recovers the true predictor exactly
when the true model's amplitude genuinely does track variance(t), unlike
the naive "just normalize the map to unit variance and reuse the same
projection formula" idea, which was checked algebraically and found to
distort even that ideal case). cov_constrained(t,x) is then fed through
the EXACT SAME, unchanged cov/variance machinery (modulated_slope_at_
time(), project_onto_modulated_monthly_patterns()) the original script
uses -- only the pattern being evaluated has changed, not how it's used.
The pattern's SHAPE can still evolve over time (raw_shape(t,x) keeps
whatever time-dependence the independent per-cell fits gave it); only
its AGGREGATE AMPLITUDE at each t is now tied to variance(t) rather than
left to float on its own.

An arbitrary fixed positive constant is implicitly folded into this
construction (see _apply_amplitude_constraint()) rather than carefully
calibrated -- harmless, since the final step-3/4 regression against the
real WWV tendency (regress_timeseries_with_autocorr_pvalue()) fits its
own overall slope against whatever PC(t) series it's given, and so
absorbs any FIXED (not time-varying) multiplicative constant automatically.

AMPLITUDE CONSTRAINT POWER (AMPLITUDE_CONSTRAINT_POWER = 1, 2, or (1, 2))
------------------
The formulas above are written for the exponent 2, cov_constrained =
raw_shape * variance(t)^2, which makes the SLOPE map's amplitude
proportional to variance(t). That is the right reconstruction ONLY if the
true SST response per unit predictor grows in proportion to the
predictor's variance. Under the usual regression assumption -- a STABLE
slope, cov_true(t,x) = slope(x) * variance(t) -- covariance's amplitude
tracks variance to the FIRST power, and the consistent constraint is
cov_constrained = raw_shape * variance(t) (power 1; constant slope-map
amplitude; PC = variance*N/D then reduces to A/B, the plain projection onto
the unit-variance shape). Checked on a toy case with the predictor's
variance growing 4x: with a stable true slope, power 1 recovers the
predictor exactly (corr 1.00, gain ~1 throughout) while power 2 distorts it
(corr 0.93, gain falling from 1.34 early to 0.58 late -- an artificial
1/variance(t) factor); with a true slope proportional to variance the
verdicts reverse. Because variance(t) itself trends in this data, the
wrong choice could create or hide a trend in the constrained products, so
BOTH are available: AMPLITUDE_CONSTRAINT_POWER = (1, 2) (the default) runs
a full pass for each, written to FORK_OUTPUT_DIR/power1 and /power2 (one
shared constrained-LOYO fold refit serves both powers). Compare the two
passes' trend diagnostics (ersst_modulation_trend_diagnostic.csv has a
constraint_power column); a conclusion that holds under both is robust to
this assumption, one that appears under only one is not.

DIAGNOSTICS ADDED HERE
------------------
plot_region_amplitude_diagnostic() plots variance(t) alongside the raw
pattern's own s_raw(t) over time, per calendar month -- directly showing
how much (if at all) they diverge, which is the empirical question this
whole fork exists to answer before trusting the constrained reconstruction
over the original. plot_region_constrained_vs_original_cumulative()
compares the cumulative reconstruction under the original (unconstrained)
pathway, this fork's constrained pathway, and the actual WWV tendency,
side by side -- the direct check for whether the negative-trending
episodes shrink/disappear under the constraint (consistent with them
being an artifact) or persist essentially unchanged (consistent with
them being real).

TROPICAL-ONLY PROJECTION
------------------
RUN_TROPICAL_PROJECTION = True adds a second projection of the SAME fitted patterns, for BOTH
pathways (original and amplitude-constrained) and both in-sample and LOYO, in which only grid
cells within TROPICAL_LAT_MIN..TROPICAL_LAT_MAX (default the main script's 23S-23N) enter the
projection sums N and D (the main script's tropical pass). The patterns are still fitted from
the full global field, the amplitude constraint still uses the GLOBAL spatial std of the pattern
(so the constraint is identical to the global pass), the fitted variance and area-mean removal
are unchanged, and the WWV series reproduced is whatever region the column names give (e.g. the
full 90S-90N band): this tests whether TROPICAL SST alone reproduces the full-band volume.
Global results and file/column names are unchanged; tropical results are ADDED as
'_PC_modulated_tropical', '_PC_modulated_loyo_tropical', '_PC_modulated_constrained_tropical',
'_PC_modulated_constrained_loyo_tropical' and matching '_implied_cum_...' columns, a 'domain'
column in the trend table, and a separate constrained-vs-original figure
('..._constrained_vs_original_tropical_<region>.png') that also draws the global-projection LOYO
curves for comparison.

WHAT THIS FORK DOES NOT CHANGE
------------------
The covariance/variance FITS themselves (modulation_regression_map_
by_month(), _fit_quadratic_in_time_2d(), _fit_log_quadratic_in_time_1d(),
the Duan smearing correction, VARIANCE_FIT_DEGREE) are completely
untouched -- reused as-is. The intercept-exclusion convention (build_
implied_cumulative()) is also untouched and still applies identically
here; this fork is answering the SEPARATE, modulation-specific question,
not revisiting the intercept question.

--------------------------------------------------------------------------
Everything below this line is the ORIGINAL modulation_regression_sst_
pattern.py module docstring, describing the shared methodology this fork
inherits unchanged (the fit machinery, the intercept-exclusion convention,
the variance-fit diagnostics, etc.) -- kept here verbatim for reference
rather than duplicated/paraphrased, so the two files' docstrings can't
drift out of sync with each other's description of the shared parts.
--------------------------------------------------------------------------

WHAT THIS CHECKS
------------------
Every SST pattern diagnosed elsewhere in this pipeline is STATIC: one
regression slope per grid cell per calendar month, fit once over the
whole record. This script asks whether the geographic pattern connecting
SST anomaly to WWV tendency has itself changed over time -- plausible if,
as the climate warms, the ocean regions that favor warm-water-volume
build-up or draw-down shift. This is an application of Roundy's own
published MODULATION REGRESSION algorithm: rather than fit one slope per
grid cell over the whole record (or refit separately in disjoint time
windows, which throws away most of the record for each window and gets
noisy fast), the regression coefficient itself is allowed to be a smooth
quadratic function of time, estimated from the FULL record at once.

METHOD
--------
The static slope at a grid cell is

    slope = dot(WWV_tendency, SST_anomaly) / dot(WWV_tendency, WWV_tendency)

(mean-centered dot products over the calendar-month window being
diagnosed -- see the main script's regression_map() / _vectorized_ols_
columns()). Modulation regression generalizes this by NOT collapsing the
window's per-timestep PRODUCTS into a single sum before dividing. Instead:

  1. At every timestep i in a calendar month's window, form the two ARRAY
     PRODUCTS: cov_i = WWV_tendency_i * SST_anomaly_i (per grid cell) and
     var_i = WWV_tendency_i * WWV_tendency_i (a single scalar per
     timestep, since it doesn't involve SST at all).
  2. Fit each array product as a function of t (whole calendar months
     elapsed since the module's EPOCH constant, 1960-01). The covariance array is
     fit as an ordinary (unconstrained) LINEAR MODEL in [1, t, t^2] --
     cov_i ~ a0 + a1*t_i + a2*t_i^2, fit independently per grid cell
     (vectorized). The variance array is instead fit in LOG SPACE -- ln
     (var_i) ~ b0 + b1*t_i + b2*t_i^2 -- and evaluated as variance(t) =
     exp(b0 + b1*t + b2*t^2) * smear_factor, one shared fit (var_i doesn't
     vary spatially). See _fit_log_quadratic_in_time_1d() for why: an
     unconstrained quadratic fit to var_i directly (like cov_i's) has no
     way to know variance can't go negative, and with a multi-decade
     record it's easy for the fitted curve to dip negative somewhere,
     usually near a record edge -- meaningless as a divisor in slope(t,x)
     = covariance(t,x)/variance(t). Fitting in log space and exponentiating
     guarantees strict positivity everywhere, at the cost of introducing a
     retransformation bias that must be corrected (the `smear_factor`,
     Duan (1983)'s smearing estimator) -- both are explained in full,
     including the numerical evidence for the bias's size, in that
     function's own docstring.
  3. This gives smooth, continuous-in-time covariance(t) and variance(t)
     -- the "instantaneous" versions of the two dot products the static
     slope divides -- without a moving window's sample-size/noise
     trade-off. The modulated slope at any time t is then simply

         slope(t, x) = covariance(t, x) / variance(t)

     a per-grid-cell pattern that smoothly evolves (quadratically) over
     the record.

Steps 1 AND 2 above are both diagnosed/projected against the SAME fully
DETRENDED SST field, sst_anom_2d_projection (seasonal cycle + linear +
quadratic trend removed over REFERENCE_START..REFERENCE_END, then a
further matched-period linear+quadratic detrend on top -- identical to
what every other pathway in this pipeline projects step 2 through). The
WWV tendency fed in as the predictor is still the REAL, undetrended
series (original_tendency), unchanged from before.

An earlier version of this script diagnosed step 1 against the SST-TREND-
RETAINED field instead (seasonal cycle only removed, SST's own real
secular trend deliberately left in), on the theory that an already-
detrended field would leave too little secular structure for the
covariance/variance polynomials to modulate against. In practice that
produced pattern maps dominated by a large, nearly spatially UNIFORM
nonzero mean rather than a genuine, spatially-differentiated
teleconnection pattern: SST's own secular warming is broadly coherent
across almost every grid cell, so once a real/undetrended (also trending)
predictor is regressed against it, the quadratic-in-time covariance fit
picks up that shared "everything is warming together" signal almost
everywhere, not a spatially-localized relationship. Removing SST's own
trend before diagnosing the pattern (this version) removes that
contamination -- at the cost of leaving less low-frequency structure for
the modulation-regression polynomials to track, the original concern that
motivated trying the trend-retained field in the first place. Unlike the
static case, the pattern being projected through now changes at every
single timestep (evaluated at that timestep's own t), so the projection
formula is applied per-timestep rather than once per calendar month (see
project_onto_modulated_monthly_patterns() below).

Since slope(t, x) = covariance(t, x) / variance(t) and variance(t) is a
single scalar per timestep (not per grid cell), the usual projection
formula PC(t) = sum_x[slope(t,x)*SST(t,x)] / sum_x[slope(t,x)^2]
simplifies algebraically -- writing N(t) = sum_x[covariance(t,x)*SST(t,x)]
and D(t) = sum_x[covariance(t,x)^2] -- to

    PC(t) = variance(t) * N(t) / D(t)

(the variance(t) factors in slope's own numerator/denominator don't fully
cancel, leaving exactly one factor of variance(t)). This is computed
directly from the covariance polynomial without ever forming slope(t,x)
at each grid cell explicitly, which also avoids amplifying noise from
dividing by variance(t) once per grid cell instead of once per timestep.

Steps 3-4 (regress the real WWV tendency on the resulting PC_modulated(t),
then integrate the fitted relationship into a cumulative reconstruction)
are otherwise identical to the rest of the pipeline, including integrating
the slope term only, no intercept (see the main script's build_implied_
cumulative()).

REMOVING THE AREA-WEIGHTED GLOBAL MEAN
------------------
Even diagnosed against the fully detrended SST field, the fitted
covariance-in-time pattern can still carry a residual, nearly spatially
UNIFORM component -- e.g. shared low-frequency variability the linear+
quadratic detrend doesn't fully remove, or just sampling noise in a
finite calendar-month window -- and that near-uniform component is
physically uninteresting here: it isn't a geographic PATTERN (the whole
point of this diagnostic) but closer to a single global-mean SST index
riding along with everything else. So before a pattern is used for
anything -- plotted, correlated early-vs-late, or projected through --
this script re-centers it to have an exactly zero AREA-WEIGHTED spatial
mean (cos(latitude) weighting, a standard equal-area approximation for a
regular lat/lon grid -- see _area_weights()) at every single t, not just
once at some reference time. Concretely, this is done ONCE, cheaply, on
each calendar month's fitted [intercept, linear, quadratic] covariance
coefficients themselves (_remove_area_weighted_mean_2d()) rather than
per-timestep on the evaluated map, since the area weighting doesn't
depend on time and the two operations commute; and because slope(t,x) =
covariance(t,x)/variance(t) with variance(t) a spatially-uniform scalar,
demeaning the covariance coefficients this way automatically demeans the
resulting slope/pattern map too, with no separate step needed. This
happens inside modulation_regression_map_by_month() itself (pass
`area_weights=None` to disable and see the raw, un-demeaned pattern), so
every downstream consumer -- the early/late pattern-map figures, the
pattern-itself spatial correlation, and the PC(t) projection -- sees only
the demeaned version.

WHAT THIS COMPARES
------------------
Two things, both answering "how much does allowing the pattern to change
over time actually matter":
  1. THE PATTERN ITSELF: the modulated pattern evaluated at the earliest
     and latest times every calendar month's own quadratic fit actually
     covers (no extrapolation -- see modulated_slope_at_time()), for a
     direct visual comparison (reusing the main script's own
     plot_region_regression_by_month() unchanged) and a per-month spatial
     correlation between the two.
  2. THE CUMULATIVE RECONSTRUCTION: PC_modulated(t)'s own implied
     cumulative WWV tendency curve -- BOTH the in-sample version and its
     own leave-one-year-out cross-validated version (see the LEAVE-ONE-
     YEAR-OUT CROSS-VALIDATION section below) -- plotted and numerically
     compared (RMS/max difference) against the main script's own already-
     computed, leave-one-year-out CROSS-VALIDATED static-pattern curves,
     loaded from ersst_cumulative_reconstruction.csv (written by a prior
     run of the main script -- this script does NOT recompute those, only
     reads them back; re-run the main script first if that file is
     missing or stale).

LEAVE-ONE-YEAR-OUT CROSS-VALIDATION
------------------
Both an IN-SAMPLE ('modulated') and a leave-one-year-out CROSS-VALIDATED
('modulated_loyo') version of the modulation-regression reconstruction are
computed (see project_onto_modulated_monthly_patterns_loyo()): for every
calendar year Y, every calendar month's quadratic-in-time covariance/
variance curves are refit excluding Y (modulation_regression_map_by_month
(..., exclude_years={...})), and only Y's own rows are then evaluated
through that Y-excluded fit -- structurally the same idea as the main
script's own project_onto_monthly_patterns_loyo(), just applied to a
curve-fit-in-time rather than a single static slope.

That difference matters more than it sounds like it should. OLS leverage
on a polynomial-in-time fit is HIGHEST at the two ends of the fitted time
range, not uniform the way it is for the static case's single scalar
slope (removing 1 year out of a multi-decade record barely moves a plain
conditional mean, regardless of which year). Concretely, for a ~40-year
record and MONTH_WINDOW_RADIUS=1 (~120 samples per calendar-month
window), a sample at either end of the record has roughly 3-4x the
leverage of one in the middle, and in a quick synthetic check, excluding
an edge year shifted the fitted curve's own value there by roughly 10-30x
more than excluding a middle year did. Excluding year Y also SHRINKS that
fold's own fitted t-range whenever Y sits near either edge, since the
training data closest to that edge is exactly what got excluded -- so an
edge year's LOYO evaluation is often genuine EXTRAPOLATION beyond its own
fold's fitted range, not just high-leverage interpolation. Practically:
expect 'modulated_loyo' to be noticeably less stable, and its skill
noticeably weaker, concentrated at the record's early and late years, in
a way the static LOYO curves structurally can't show.

To make that visible rather than silently averaged away: every LOYO
evaluation is checked against its OWN fold's fitted `t_min`/`t_max` for
that calendar month (see project_onto_modulated_monthly_patterns_loyo()'s
EXTRAPOLATION DIAGNOSTIC), and any calendar year with at least one
out-of-range evaluation is shaded on the comparison figure
(plot_region_modulated_vs_static_cumulative()) and listed, per year, with
its fold's own fitted t-range width, in
ersst_modulation_loyo_fold_diagnostics.csv. LOYO_BUFFER_YEARS (0 by
default, matching the main script's own LOYO_BUFFER_YEARS) widens the
excluded window around each held-out year the same way it does for the
static case -- but raising it here shrinks each fold's t-range further
too, so it disproportionately hurts exactly the edge years' stability;
start at 0 and only raise it if adjacent-year leakage (e.g. an ENSO event
straddling a Dec/Jan boundary) turns out to matter more than that cost.

LOYO is cached the same way as the main script's own (see
MODULATION_LOYO_CACHE_DIR/USE_MODULATION_LOYO_CACHE), in a SEPARATE
directory so its cache files don't collide with the main script's own
LOYO cache entries for the same region/threshold. Cost is roughly N_YEARS
refits of modulation_regression_map_by_month(), the same order of
magnitude as the main script's own static-pattern LOYO.

RAW PC(t) EXPORT
------------------
In addition to the cumulative-reconstruction CSVs, main() also writes the
raw (non-cumulative) PC_modulated(t) and PC_modulated_loyo(t) projection
series themselves to MODULATION_PC_SERIES_CSV_NAME -- the modulated-
pattern analog of the main script's own PC_SERIES_CSV_NAME/pc_series_by_
col export. "{ddt_col}_PC_modulated_loyo" is only written when that
region/threshold's LOYO pathway had >=10 valid out-of-fold months (see
above); a downstream script should treat its absence as "not enough LOYO
coverage," not a bug. This is what lets a downstream script (e.g.
sst_solar_combined_wwv_regression.py) use the time-varying pattern as a
predictor in its own regression without redoing this script's own SST
pattern diagnosis.

VARIANCE FIT DIAGNOSTIC PLOTS
------------------
The variance array's log-quadratic fit (_fit_log_quadratic_in_time_1d())
is never checked visually elsewhere in this script -- only its final
effect (the resulting slope/PC(t) numbers) is. main() calls
plot_region_variance_fit_diagnostic() once per region/threshold (right
after the in-sample patterns_by_month is computed, with store_variance_
debug=True) to write a 12-panel (one per calendar month) figure: a
scatter of the actual squared-predictor samples against time, with BOTH
the bias-corrected fit actually used everywhere else and the naive
(uncorrected) fit drawn for contrast, plus each panel's own log-space R².
This directly answers "how well do the intercept/linear/quadratic terms
track the real data" by eye, and makes the smearing correction's
practical effect visible against the real data rather than only argued
for in _fit_log_quadratic_in_time_1d()'s own docstring. Only the IN-
SAMPLE fit is diagnosed this way -- the LOYO pathway's ~N_YEARS per-fold
refits never pass store_variance_debug=True (one diagnostic figure per
region/threshold is the useful granularity here, not one per fold).

VARIANCE FIT POLYNOMIAL DEGREE
------------------
The variance array's log-space fit (_fit_log_quadratic_in_time_1d()) is
log-QUADRATIC (degree 2: intercept + linear + quadratic, 3 coefficients)
by default -- VARIANCE_FIT_DEGREE below controls this, and is the only
thing that needs to change to try a higher degree; every function that
touches the variance fit (modulation_regression_map_by_month(),
modulated_slope_at_time(), project_onto_modulated_monthly_patterns(),
project_onto_modulated_monthly_patterns_loyo(), plot_region_variance_
fit_diagnostic()) reads the resulting coefficient array's own length
rather than assuming 3, so raising VARIANCE_FIT_DEGREE to 3 (cubic) or
4 (quartic) or higher needs no other code change.

Going past quadratic is an explicit trade-off, not a free upgrade: a
cubic adds one more coefficient (4 vs. 3) fit from the same data, so (a)
it needs one more valid timestep per calendar month just to be fittable
(5 vs. 4 -- see _fit_quadratic_in_time_1d()'s degree+2 threshold), (b) it
has strictly more flexibility to fit NOISE rather than signal, since a
chi-square(1)-shaped quantity like var_i is noisy to begin with (see
_fit_log_quadratic_in_time_1d()'s own docstring), and (c) a higher-degree
polynomial's curvature is NOT constrained to a single bend the way a
quadratic's is, so it has more freedom to swing sharply right at the
record's edges (highest-leverage region for any polynomial-in-time OLS
fit) -- exactly where project_onto_modulated_monthly_patterns_loyo()'s
own LOYO folds are most exposed to extrapolation risk (see that
function's EXTRAPOLATION DIAGNOSTIC paragraph). plot_region_variance_
fit_diagnostic()'s scatter-plus-fit-curve panels (and their log-space R²)
are the intended way to judge, by eye and by number, whether a higher
degree is actually buying a visibly better fit to the real data here, or
just adding wiggle -- some calendar months/regions may show a clearly
better fit at a higher degree while others look no better or actively
worse, which is exactly the kind of month-by-month heterogeneity that
diagnostic is for surfacing.

COVARIANCE FIT POLYNOMIAL DEGREE
------------------
The covariance array's spatial PATTERN fit (_fit_quadratic_in_time_2d(),
step 2's cov_i ~ a0 + a1*t + a2*t^2 + ...) is independently configurable
via COV_FIT_DEGREE below, same mechanism as VARIANCE_FIT_DEGREE: every
function that touches cov_coeffs (modulated_slope_at_time(),
project_onto_modulated_monthly_patterns(), project_onto_modulated_
monthly_patterns_loyo(), this fork's own _apply_amplitude_constraint()
and plot_region_amplitude_diagnostic()) reads cov_coeffs.shape[1] (or
builds its design matrix from _poly_design_1d(t, cov_coeffs.shape[1]))
rather than assuming 3, so raising COV_FIT_DEGREE needs no other code
change. The two degrees are independent -- VARIANCE_FIT_DEGREE and
COV_FIT_DEGREE can be set separately, since they fit conceptually
different quantities (a single scalar series vs. a per-grid-cell spatial
pattern).

Raising COV_FIT_DEGREE is a BIGGER step than raising VARIANCE_FIT_DEGREE,
for one structural reason: the covariance fit runs once PER GRID CELL
(thousands of independent small-sample OLS fits per calendar month, one
per cov_i), not once per month like the variance fit, so every trade-off
above (more free parameters chasing the same handful of ENSO events in
the fitted window, more freedom to swing at the record's edges) applies
thousands of times over rather than once, and the LOYO refit cost scales
with it too. There is no existing diagnostic figure analogous to
plot_region_variance_fit_diagnostic() for the covariance fit (that would
mean one scatter-plus-fit-curve panel per grid cell, not practical at
this grid's resolution); the closest available check is comparing the
resulting slope/PC(t) reconstruction's own skill (R²) and cumulative-
curve behavior across degrees via the existing figures, including this
fork's own plot_region_constrained_vs_original_cumulative().

WHAT THIS IS NOT
------------------
Not a significance test on the pattern itself: plot_region_regression_
by_month() is called here with an all-NaN p-value array (so nothing gets
hatched) because propagating the polynomial coefficients' own sampling
uncertainty through the covariance/variance ratio isn't implemented yet
-- only the final PC_modulated(t) ~ WWV tendency regression (steps 3-4)
gets an ordinary, autocorrelation-adjusted p-value, exactly like the rest
of this pipeline.
"""
from __future__ import annotations

import sys
import hashlib
import pickle
from pathlib import Path

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import matplotlib.dates as mdates
from matplotlib.lines import Line2D

import ersst_wwv_regression_detrended_projection as m

# --------------------------------------------------------------------------
# CONFIG
# --------------------------------------------------------------------------
OUTPUT_DIR = m.OUTPUT_DIR
# CUMULATIVE_CSV_PATH is a READ of the static-pattern script's own already-
# written output (for the static-vs-modulated comparison) -- stays
# pointing at the shared, un-forked location; nothing this fork writes
# should ever collide with it.
CUMULATIVE_CSV_PATH = OUTPUT_DIR / m.abbreviate_filename("ersst_cumulative_reconstruction.csv")

# Every file THIS FORK WRITES (as opposed to reads) goes under its own
# subdirectory of OUTPUT_DIR, mirroring the mods/ convention sst_solar_
# combined_wwv_regression.py uses for its own figures -- so running this
# fork against the SAME real OUTPUT_DIR the original modulation_
# regression_sst_pattern.py script uses can never overwrite or collide
# with that script's own (identically-named, by design, where the
# underlying content is identical) output files.
FORK_OUTPUT_DIR = OUTPUT_DIR / "amplitude_constrained"

# Raw (non-cumulative) PC(t) projection series -- the modulated-pattern
# analog of the main script's own PC_SERIES_CSV_NAME/pc_series_by_col
# export (see that script's "Wrote raw (non-cumulative) PC(t) projection
# series" message). Written at the end of main() so a downstream script
# (e.g. sst_solar_combined_wwv_regression.py) can use PC_modulated(t) as a
# predictor without redoing this script's own SST pattern diagnosis. Adds
# "_amplitude_constrained" PC(t) columns alongside the original ones (see
# main()) -- same filename as the original script's own export would use,
# but under FORK_OUTPUT_DIR so it can never collide with that file.
MODULATION_PC_SERIES_CSV_NAME = m.abbreviate_filename("ersst_modulation_pc_series.csv")

MONTH_WINDOW_RADIUS = m.MONTH_WINDOW_RADIUS
REFERENCE_START = m.REFERENCE_START
REFERENCE_END = m.REFERENCE_END

# LEAVE-ONE-YEAR-OUT CROSS-VALIDATION for the modulation regression itself
# (see project_onto_modulated_monthly_patterns_loyo() and the module
# docstring's LEAVE-ONE-YEAR-OUT CROSS-VALIDATION section). 0, matching the
# main script's own LOYO_BUFFER_YEARS, keeps each fold's fitted t-range as
# wide as possible -- widening it shrinks the training range near whichever
# year is held out, which matters more here than for the main script's
# static (time-independent) pattern, since a quadratic-in-time fit's
# leverage is highest right at the edges of its own fitted range.
LOYO_BUFFER_YEARS = m.LOYO_BUFFER_YEARS

# Degree of the polynomial-in-time fit used for the VARIANCE array
# (predictor_i^2 -- see _fit_log_quadratic_in_time_1d()). 2 (quadratic) is
# the long-standing default this pipeline is validated against; every
# function downstream of modulation_regression_map_by_month() reads the
# fitted coefficient array's own length rather than assuming 3, so this is
# the only line that needs to change to try a higher degree (3 = cubic,
# 4 = quartic, etc., one more coefficient each).
VARIANCE_FIT_DEGREE = 4

# Degree of the polynomial-in-time fit used for the COVARIANCE array (the
# per-grid-cell spatial PATTERN itself, predictor_i * SST_anomaly_i -- see
# _fit_quadratic_in_time_2d()), independent of VARIANCE_FIT_DEGREE above
# (see the module docstring's COVARIANCE FIT POLYNOMIAL DEGREE section).
# 2 (quadratic) is the long-standing default this pipeline is validated
# against; every function downstream of modulation_regression_map_by_
# month() reads cov_coeffs.shape[1] (or the design matrix it builds from
# it) rather than assuming 3, so this is the only line that needs to
# change to try a higher degree. Raising this is a bigger step than
# raising VARIANCE_FIT_DEGREE: the covariance fit runs once PER GRID
# CELL (thousands of independent fits per calendar month, vs. the
# variance fit's one), so a higher degree multiplies both the per-cell
# overfitting risk and the LOYO refit cost accordingly -- doubly so in
# THIS fork, which already refits twice per fold (original +
# amplitude-constrained pathways).
COV_FIT_DEGREE = 1

# Time origin for every polynomial-in-time fit: t is whole calendar months
# elapsed since this date (see _months_elapsed()), and is placed near the
# MIDDLE of the WWV record (1980-present) so that t runs roughly
# symmetrically negative-to-positive (about -250 .. +250 months) over the
# fitted data. History: originally the SST record's first month (1854-01),
# which put the WWV era at t ~ 1500-2050 and made the power terms enormous
# (design-matrix condition number ~1e13 cubic and ~3e17 quartic -- the
# latter beyond float64 lstsq's resolution, so it silently dropped a
# component); then 1960-01 (WWV era at t ~ 240-780; ~8e9 cubic, ~2e13
# quartic).
# Centering on mid-record roughly decouples the even and odd powers
# (corr(t, t^2) ~ 0) and shrinks the largest column by ~10x per power; the
# separate TIME_SCALE_MONTHS rescaling below does the rest. Predictions are
# mathematically identical to any other origin -- only conditioning and the
# meaning of the coefficients change: the intercept is the fitted value AT
# THIS DATE, the linear coefficient its rate of change there (per decade,
# see TIME_SCALE_MONTHS), and so on -- directly interpretable, and
# comparable across LOYO folds and calendar months because the origin is a
# fixed constant (never a per-fit mean). Timesteps BEFORE this date get
# negative t, which _months_elapsed()/_poly_design_1d() handle fine.
# NOTE: changing this changes every fitted coefficient's meaning, so it is
# hashed into the LOYO cache key (see _modulation_loyo_cache_key()).
EPOCH = pd.Timestamp("2002-01-01")

# Time unit used INSIDE the polynomial design matrix (see _poly_design_1d()):
# t in months is divided by this before being raised to powers, so the
# fitted/evaluated variable is t in DECADES. Every caller still passes and
# stores t in MONTHS (t_min/t_max, plot axes, "months since epoch" labels
# are all unchanged); only the coefficients' units change -- coefficient k
# is per decade^k. Brings every design column to order one (cubic
# condition number ~9 instead of ~1e7 months-centered). Hashed into the
# LOYO cache key.
TIME_SCALE_MONTHS = 120.0

# Which power of variance(t) the amplitude-constrained reconstruction uses
# (see _apply_amplitude_constraint() and the module docstring's AMPLITUDE
# CONSTRAINT POWER section):
#   1 -> cov_constrained(t,x) = raw_shape(t,x) * variance(t)
#        The slope map's amplitude is CONSTANT in time. This is the
#        constraint consistent with a STABLE regression relationship
#        (SST response per unit predictor does not change just because the
#        predictor's variance does): cov_true = slope*variance, so cov's
#        amplitude tracks variance(t) to the FIRST power.
#   2 -> cov_constrained(t,x) = raw_shape(t,x) * variance(t)^2
#        The slope map's amplitude is PROPORTIONAL to variance(t). Correct
#        only if the SST response per unit predictor really grows in
#        proportion to the predictor's variance; if the true relationship
#        is stable, this imposes an artificial 1/variance(t) gain on PC(t).
# An int runs that one power; a tuple/list such as (1, 2) runs BOTH, each
# as its own full pass written to FORK_OUTPUT_DIR / "power1", "power2"
# (the constrained LOYO fold refits are shared between the powers -- one
# refit, one cached result -- so running both costs little more than one).
AMPLITUDE_CONSTRAINT_POWER = (1, 2)

# Set by main() for each pass; read by the main-block code. Not a setting.
_ACTIVE_CONSTRAINT_POWER = 2


def _constraint_powers(value=None) -> tuple[int, ...]:
    """Normalize AMPLITUDE_CONSTRAINT_POWER (int or iterable of ints) to a
    sorted tuple of unique powers, each 1 or 2; raises ValueError otherwise."""
    if value is None:
        value = AMPLITUDE_CONSTRAINT_POWER
    vals = (value,) if np.isscalar(value) else tuple(value)
    out = tuple(sorted({int(v) for v in vals}))
    if not out or any(v not in (1, 2) for v in out):
        raise ValueError(f"AMPLITUDE_CONSTRAINT_POWER must be 1, 2, or a tuple of those; got {value!r}")
    return out

# Long-term-trend diagnostic (see m.implied_trend_diagnostic()): for every
# in-sample / LOYO PC(t), prints mean(PC), the fitted slope, the implied
# vs. actual long-term trend (km^3/yr) of the slope-only cumulative curve,
# and a phase-randomization-null p-value + verdict ("strengthens" /
# "weakens" / "indeterminate"), and writes them all to
# ersst_modulation_trend_diagnostic.csv. Trust the LOYO rows; in-sample
# rows are optimistic (see the function's CAVEAT FOR IN-SAMPLE PCs).
RUN_TREND_DIAGNOSTIC = True

# Also write the early/late SST pattern maps of the AMPLITUDE-CONSTRAINED
# patterns (the ones PC_modulated_constrained is projected onto), in addition to
# the original unconstrained early/late maps. Files: es_rg_by_seas_mod_constrained_{early,late}_...
# (4-season) and es_rg_by_mo_mod_constrained_{early,late}_... (12-month), inside
# amplitude_constrained/power1 and power2.
PLOT_CONSTRAINED_PATTERN_MAPS = True

# Tropical-only projection pass (see the module docstring's TROPICAL-ONLY PROJECTION section).
# The global pass always runs.
RUN_TROPICAL_PROJECTION = True
TROPICAL_LAT_MIN = m.TROPICAL_LAT_MIN
TROPICAL_LAT_MAX = m.TROPICAL_LAT_MAX
TREND_NULL_N = 2000     # phase-randomized surrogates per diagnostic (cheap: FFT + one dot product each)
TREND_NULL_SEED = 321
TREND_ALPHA = 0.05      # two-sided significance level for the verdict
TREND_CSV_NAME = m.abbreviate_filename("ersst_modulation_trend_diagnostic.csv")

# Cached the same way as the main script's own static-pattern LOYO (see
# LOYO_CACHE_DIR/USE_LOYO_CACHE there) -- a SEPARATE directory, since the
# cache filenames ("{region}_thr{threshold}.pkl") would otherwise collide
# with the main script's own cache entries for the same region/threshold.
MODULATION_LOYO_CACHE_DIR = m.LOYO_CACHE_DIR.parent / "modulation_loyo_cv_amplitude_constrained"
USE_MODULATION_LOYO_CACHE = m.USE_LOYO_CACHE
_MODULATION_LOYO_CACHE_SCHEMA_VERSION = 6  # v6: LOYO result may carry tropical-projection PC series.
# v5: EPOCH moved to 2002-01 (mid-record) and the design matrix
# now works in decades (TIME_SCALE_MONTHS); both change every coefficient's
# meaning, so pre-v5 caches must be refit.
# v4: cache key now hashes EPOCH (time origin
# of every polynomial-in-time fit); every pre-v4 cache was fit with t counted
# from 1854-01 and must not be reused.
# v3: cache key now also hashes cov_fit_degree, and the
# fold-year loop itself was restricted to years the predictor actually
# covers (see project_onto_modulated_monthly_patterns_loyo()) -- bumping
# forces any pre-v3 on-disk cache (which may hold fold_t_range_by_year
# entries for predictor-free years that no longer get computed) to be
# treated as stale and refit, rather than silently reused as-is.
# v2: cache key hashes variance_fit_degree.

# Line colors for the modulated-vs-static comparison figure -- distinct
# from each other; MODULATED_COLOR intentionally matches m.IMPLIED_COLOR
# (blue), the color every other single-implied-curve figure in this
# pipeline uses for its "implied" line. MODULATED_LOYO_COLOR uses the one
# remaining color in the shared 4-color INDEX_LINE_COLORS palette not
# already claimed by one of the other three curves here (m.IMPLIED_COLOR
# IS INDEX_LINE_COLORS[0], so reusing that index for the LOYO curve would
# make it visually indistinguishable from 'modulated').
MODULATED_COLOR = m.IMPLIED_COLOR                          # blue
MODULATED_LOYO_COLOR = m.INDEX_LINE_COLORS[3]                # purple
STATIC_TREND_RETAINED_COLOR = m.INDEX_LINE_COLORS[2]        # green
STATIC_SST_TREND_RETAINED_COLOR = m.INDEX_LINE_COLORS[1]    # orange

# Line colors for THIS FORK'S OWN constrained-vs-original comparison figure
# (plot_region_constrained_vs_original_cumulative()). The shared 4-color
# m.INDEX_LINE_COLORS palette is already fully claimed by the four colors
# directly above, so the amplitude-constrained pathway's two curves
# ("modulated_constrained" in-sample and its LOYO counterpart) get two
# genuinely new hues, chosen to stay visually distinct from all four
# existing ones (no blue/orange/green/purple) and from each other.
CONSTRAINED_COLOR = "#d6365a"       # crimson/red -- amplitude-constrained, in-sample
CONSTRAINED_LOYO_COLOR = "#1b9e8f"  # teal -- amplitude-constrained, LOYO cross-validated

SHOW_PLOTS = False


# --------------------------------------------------------------------------
# Area weights (for removing the area-weighted global mean from a pattern)
# --------------------------------------------------------------------------


def _area_weights(lat: np.ndarray, nx: int) -> np.ndarray:
    """Flattened (ny*nx,) area weight for each grid cell of a `(ny, nx)`
    regular lat/lon grid, proportional to cos(latitude) (a standard
    equal-area approximation for a regular-lat/lon grid -- each cell's
    true area is proportional to cos(lat)*d(lat)*d(lon), and d(lat)/d(lon)
    are both constant here). Flattened in the same row-major (lat outer,
    lon inner) order load_ersst()/main() use everywhere else (`sst.reshape
    (len(sst_time), ny * nx)`), so this lines up element-for-element with
    every other flattened (n_grid,) array in this script.
    """
    w_lat = np.cos(np.deg2rad(lat))
    return np.repeat(w_lat, nx)


def _remove_area_weighted_mean_2d(coeffs_2d: np.ndarray, area_weights: np.ndarray) -> np.ndarray:
    """Subtract the area-weighted mean, taken independently over each of
    `coeffs_2d`'s (n_grid, k) columns (ignoring NaN/land cells in that
    column), from every valid cell in that column. Used to remove the
    area-weighted global mean from a quadratic-in-time covariance-
    coefficient array -- see modulation_regression_map_by_month()'s
    `demean_area_weighted` argument and the module docstring's REMOVING
    THE AREA-WEIGHTED GLOBAL MEAN section. Because the area weights don't
    depend on time, demeaning column-by-column here is exactly equivalent
    to (but far cheaper than) evaluating the quadratic at every t and
    demeaning each resulting map separately: for any t, area_weighted_mean
    _x[a0(x) + a1(x)*t + a2(x)*t^2] = area_weighted_mean_x[a0(x)] +
    area_weighted_mean_x[a1(x)]*t + area_weighted_mean_x[a2(x)]*t^2 (mean
    over x and evaluation at a fixed t commute), so subtracting each
    column's own area-weighted mean, once, guarantees the reconstructed
    map is area-weighted-zero-mean at EVERY t, not just at one reference
    time.
    """
    out = coeffs_2d.copy()
    for k in range(coeffs_2d.shape[1]):
        column = coeffs_2d[:, k]
        valid = ~np.isnan(column)
        if not valid.any():
            continue
        w = area_weights[valid]
        w_sum = w.sum()
        if w_sum <= 0:
            continue
        weighted_mean = float(np.sum(column[valid] * w) / w_sum)
        out[valid, k] = column[valid] - weighted_mean
    return out


# --------------------------------------------------------------------------
# AMPLITUDE-CONSTRAINED RECONSTRUCTION (this fork's only real addition --
# see the module docstring's THE FIX section for the motivation/derivation
# summary; this is the full derivation)
# --------------------------------------------------------------------------


def _spatial_std_weighted(pattern: np.ndarray, area_weights: np.ndarray | None) -> np.ndarray | float:
    """Area-weighted spatial standard deviation of a raw (evaluated)
    covariance pattern, ignoring NaN/land cells -- this is `s_raw(t)` in
    the module docstring's THE FIX section. `pattern` is either (n_grid,)
    (a single timestep's evaluated map, e.g. from modulated_slope_at_
    time()) or (n_rows, n_grid) (a batch of timesteps, e.g. from project_
    onto_modulated_monthly_patterns()); returns a float or an (n_rows,)
    array to match. `area_weights` may be None (falls back to an
    unweighted/uniform-weight std, i.e. every valid grid cell counted
    equally); when given, should be the same (n_grid,) array used
    elsewhere in this module (see _area_weights()).

    Computes the weighted mean first and subtracts it before squaring,
    even though cov_coeffs is already area-weighted-demeaned by
    modulation_regression_map_by_month() (when `area_weights` was passed
    there) and so this mean should already be ~0 at every t -- this
    function doesn't assume that's been done, so it stays correct
    (computes a genuine standard deviation, not just an RMS) even if
    fed an un-demeaned pattern.

    A row with fewer than 2 valid (non-NaN) cells, or whose weights sum
    to <= 0, returns NaN for that row (division by this result is the
    caller's responsibility to guard -- see _apply_amplitude_constraint()).
    """
    pattern = np.asarray(pattern, dtype=float)
    one_d = pattern.ndim == 1
    rows = pattern[None, :] if one_d else pattern

    n_rows, n_grid = rows.shape
    if area_weights is None:
        w_full = np.ones(n_grid)
    else:
        w_full = np.asarray(area_weights, dtype=float)

    out = np.full(n_rows, np.nan)
    for i in range(n_rows):
        row = rows[i]
        valid = ~np.isnan(row)
        if valid.sum() < 2:
            continue
        w = w_full[valid]
        w_sum = w.sum()
        if w_sum <= 0:
            continue
        weighted_mean = float(np.sum(row[valid] * w) / w_sum)
        weighted_var = float(np.sum(w * (row[valid] - weighted_mean) ** 2) / w_sum)
        out[i] = np.sqrt(weighted_var) if weighted_var > 0 else np.nan

    return float(out[0]) if one_d else out


def _apply_amplitude_constraint(
    pattern: np.ndarray, variance_val: np.ndarray | float, area_weights: np.ndarray | None,
    power: int = 2,
) -> np.ndarray:
    """Replace a raw, independently-per-cell-fit covariance pattern
    `cov_raw(t,x)` with its AMPLITUDE-CONSTRAINED reconstruction

        cov_constrained(t,x) = [cov_raw(t,x) / s_raw(t)] * variance(t)^power

    with `power` = 2 (the original, default) or 1 (see AMPLITUDE_CONSTRAINT_
    POWER's comment and the module docstring's AMPLITUDE CONSTRAINT POWER
    section for which assumption each encodes: power=2 makes the SLOPE
    map's amplitude proportional to variance(t); power=1 makes it constant,
    the stable-regression case). The derivation below is written out for
    power=2; for power=1 the same steps give cov_constrained = raw_shape *
    variance(t), slope_constrained = raw_shape (constant amplitude), and the
    projection PC = variance*N/D collapses to A/B (A = sum(shape*SST),
    B = sum(shape^2)) -- recovering x(t) exactly when the true SST response
    per unit predictor is stable.

    (see the module docstring's THE FIX section). `pattern` is cov_raw
    evaluated the same way the original script always has (design_t @
    cov_coeffs, or design_rows @ cov_coeffs.T -- (n_grid,) or (n_rows,
    n_grid)); `variance_val` is the already-fitted, bias-corrected
    variance(t) at the SAME t(s) (a float for a single t, an (n_rows,)
    array for a batch -- must align 1:1 with `pattern`'s rows).

    DERIVATION (why the square, and why this is the "right" degree-2
    power rather than degree-1 or any other): write raw_shape(t,x) =
    cov_raw(t,x)/s_raw(t), a unit-spatial-variance pattern carrying only
    SHAPE. We want the resulting SLOPE pattern, slope_constrained(t,x) =
    cov_constrained(t,x)/variance(t), to have an amplitude that scales
    exactly proportionally to variance(t) itself -- i.e.
    slope_constrained(t,x) = raw_shape(t,x) * variance(t) (up to a fixed
    constant). Solving cov_constrained(t,x) = slope_constrained(t,x) *
    variance(t) = raw_shape(t,x) * variance(t)^2 gives exactly the
    formula above -- the square is what makes variance(t) cancel exactly
    once (not zero, not twice) when this gets divided by variance(t)
    again downstream to recover the slope.

    WORKED TOY-CASE CHECK (confirms this is right, and that the more
    "obvious" naive alternative -- plugging a plain unit-variance-
    normalized pattern straight into the existing var(t)*N(t)/D(t)
    projection formula, with NO re-multiplication by variance(t) at all
    -- is WRONG): suppose the true model is y(t) = slope_TRUE(t)*x(t)
    with slope_TRUE(t) = raw_shape_TRUE(t)*C*variance(t) for some fixed
    constant C (i.e. the true amplitude genuinely does track variance(t),
    the case this construction is designed for). Projecting y(t) onto
    THIS function's slope_constrained(t) = raw_shape(t)*variance(t)
    (assuming raw_shape correctly estimated) recovers x(t) exactly, up to
    the fixed constant C that the final step-3/4 regression absorbs --
    verified algebraically (see this fork's module docstring and the
    delivery conversation this fork was built from) and in test_
    amplitude_constraint.py's Test 2. The naive "just normalize, reuse
    the unmodified formula, no variance(t) re-multiplication" alternative
    was checked the same way and found to recover x(t)*variance(t)
    instead -- a spurious, time-varying distortion, even in this exact
    ideal case -- which is why this function exists rather than a one-
    line normalization.

    Returns an array the same shape as `pattern`, NaN wherever s_raw(t)
    couldn't be computed (see _spatial_std_weighted()) or variance_val
    is non-finite/non-positive at that row -- propagating NaN rather than
    raising, consistent with how the rest of this pipeline handles a
    single bad month/fold without aborting the whole run.
    """
    if power not in (1, 2):
        raise ValueError(f"power must be 1 or 2, got {power!r}")
    pattern = np.asarray(pattern, dtype=float)
    one_d = pattern.ndim == 1
    rows = pattern[None, :] if one_d else pattern
    var_arr = np.atleast_1d(np.asarray(variance_val, dtype=float))
    if one_d and var_arr.shape[0] != 1:
        raise ValueError("variance_val must be a scalar when pattern is 1-D")
    if (not one_d) and var_arr.shape[0] == 1 and rows.shape[0] > 1:
        var_arr = np.full(rows.shape[0], var_arr[0])
    if var_arr.shape[0] != rows.shape[0]:
        raise ValueError(
            f"variance_val has {var_arr.shape[0]} row(s) but pattern has {rows.shape[0]}"
        )

    s_raw = np.atleast_1d(_spatial_std_weighted(rows, area_weights))
    bad = ~np.isfinite(s_raw) | (s_raw <= 0) | ~np.isfinite(var_arr) | (var_arr <= 0)

    with np.errstate(invalid="ignore", divide="ignore"):
        raw_shape = rows / s_raw[:, None]
        constrained = raw_shape * (var_arr[:, None] ** power)
    constrained[bad, :] = np.nan

    return constrained[0] if one_d else constrained


# --------------------------------------------------------------------------
# Time index: whole calendar months elapsed since a shared epoch
# --------------------------------------------------------------------------


def _months_elapsed(time_index: pd.DatetimeIndex, epoch: pd.Timestamp) -> np.ndarray:
    """Integer count of whole calendar months between `epoch` and each
    timestamp in `time_index` (e.g. epoch=2001-06, timestamp=2003-01 ->
    19). Exact for the regularly-spaced monthly grids this pipeline uses
    throughout (unlike a days/30.4-style approximation), and matches t's
    definition in the module docstring: "months elapsed since the SST
    record's first month" -- now since EPOCH (2002-01) instead.
    """
    years = np.asarray(time_index.year)
    months = np.asarray(time_index.month)
    return ((years - epoch.year) * 12 + (months - epoch.month)).astype(float)


# --------------------------------------------------------------------------
# Modulation regression: quadratic-in-time fits to the array products
# --------------------------------------------------------------------------


def _fit_quadratic_in_time_2d(t_months: np.ndarray, values_2d: np.ndarray, degree: int = 2) -> np.ndarray:
    """OLS-fit each column of `values_2d` (n, n_grid) against [1, t, t^2,
    ..., t^degree], returning (n_grid, degree+1) coefficients [intercept,
    linear, quadratic, ...]. `degree` defaults to 2 (quadratic, the
    long-standing fixed behavior this function used to have -- kept as
    the default so every existing call site that doesn't pass `degree`
    is unaffected) but is otherwise unconstrained, mirroring how
    _fit_quadratic_in_time_1d()'s own `degree` parameter works for the
    variance array (see the module docstring's COVARIANCE FIT POLYNOMIAL
    DEGREE section for what raising it trades off). Despite the name
    (kept for historical/call-site continuity), this is no longer
    hard-coded to quadratic.

    NaN rows within a column (e.g. a covariance-array column at a land
    cell, where SST -- and so every product -- is NaN throughout) are
    dropped for that column's own fit, mirroring the main script's
    fit_seasonal_trend()'s complete/partial split; a column with fewer
    than `degree + 2` valid rows (need `degree + 1` params + >=1 dof)
    stays NaN throughout -- the same margin the original quadratic-only
    version used (4 valid rows for 3 params). This margin is enforced for
    EVERY column, complete or partial -- including the "complete" (no NaN
    anywhere) fast path, which an exactly-at-the-margin call (total row
    count `n` itself below `degree + 2`) could otherwise slip through
    un-checked, since lstsq happily returns an exactly-determined (zero
    degrees of freedom) solution rather than failing.
    """
    n, n_grid = values_2d.shape
    n_params = degree + 1
    design = _poly_design_1d(t_months, n_params)
    coeffs = np.full((n_grid, n_params), np.nan)

    if n < n_params + 1:
        return coeffs

    valid = ~np.isnan(values_2d)
    complete = valid.all(axis=0)
    if complete.any():
        c, *_ = np.linalg.lstsq(design, values_2d[:, complete], rcond=None)
        coeffs[complete, :] = c.T

    partial = valid.any(axis=0) & ~complete
    for j in np.flatnonzero(partial):
        rows = valid[:, j]
        if rows.sum() < n_params + 1:
            continue
        c_j, *_ = np.linalg.lstsq(design[rows], values_2d[rows, j], rcond=None)
        coeffs[j, :] = c_j
    return coeffs


def _poly_design_1d(t: np.ndarray | float, n_terms: int) -> np.ndarray:
    """Design matrix (or row) for an intercept + t + t^2 + ... +
    t^(n_terms-1) polynomial fit/evaluation: column k is t**k, for
    k = 0..n_terms-1 -- the shared building block every variance-fit
    function in this module uses to stay agnostic to the configured
    VARIANCE_FIT_DEGREE (n_terms = degree + 1) rather than hard-coding
    [1, t, t^2]. `t` may be a scalar (returns a (n_terms,) row, for a
    single-timestep evaluation like modulated_slope_at_time()'s) or a
    (n,) array (returns an (n, n_terms) matrix, for a fit or a multi-
    timestep evaluation like project_onto_modulated_monthly_patterns()'s).

    `t` is given in MONTHS since EPOCH but is divided by TIME_SCALE_MONTHS
    (120) here, so the polynomial variable -- and therefore every fitted
    coefficient's units -- is DECADES since EPOCH (coefficient k is per
    decade^k). This is the single place that happens: every fit and every
    evaluation in this module builds its design matrix through here.
    """
    t_arr = np.asarray(t, dtype=float) / TIME_SCALE_MONTHS  # months -> decades
    powers = np.arange(n_terms)
    if t_arr.ndim == 0:
        return t_arr ** powers
    return t_arr[:, None] ** powers[None, :]


def _fit_quadratic_in_time_1d(t_months: np.ndarray, values_1d: np.ndarray, degree: int = 2) -> np.ndarray:
    """Same as _fit_quadratic_in_time_2d() for a single (n,) series --
    used for the variance array, which has no spatial dimension (WWV
    tendency squared doesn't depend on grid location). `degree` defaults
    to 2 (quadratic, matching _fit_quadratic_in_time_2d()'s own fixed
    degree) but is otherwise unconstrained -- this is the generic
    polynomial-in-time OLS fit _fit_log_quadratic_in_time_1d() uses (in
    log space) with whatever degree VARIANCE_FIT_DEGREE specifies: see
    the module docstring's VARIANCE FIT POLYNOMIAL DEGREE section.
    Returns (degree+1,) coefficients [intercept, linear, quadratic,
    ...], all-NaN if fewer than degree+2 valid rows (need degree+1
    params + >=1 dof, same margin the original quadratic-only version
    used: 4 valid rows for 3 params).
    """
    valid = ~np.isnan(values_1d)
    n_params = degree + 1
    if valid.sum() < n_params + 1:
        return np.full(n_params, np.nan)
    design = _poly_design_1d(t_months[valid], n_params)
    coeffs, *_ = np.linalg.lstsq(design, values_1d[valid], rcond=None)
    return coeffs


_LOG_VARIANCE_FLOOR = 1e-12


def _fit_log_quadratic_in_time_1d(
    t_months: np.ndarray, values_1d: np.ndarray, degree: int = VARIANCE_FIT_DEGREE
) -> tuple[np.ndarray, float]:
    """Positive-definite analog of _fit_quadratic_in_time_1d(), used for the
    variance array product (predictor_i * predictor_i) instead of the plain
    (unconstrained) OLS quadratic fit that function does. Despite the name
    (kept for historical/call-site continuity -- this is the function every
    existing docstring and test file already refers to), the fit's degree
    is `degree` (default VARIANCE_FIT_DEGREE, 2 = quadratic), NOT hard-
    coded to 2 -- see the module docstring's VARIANCE FIT POLYNOMIAL
    DEGREE section for what raising it trades off.

    WHY: predictor_i^2 for a mean-centered predictor is a noisy, right-
    skewed quantity (chi-square(1)-shaped for a roughly Gaussian predictor)
    -- individual values are frequently much larger than the underlying
    "instantaneous variance" the polynomial is trying to track, and
    occasionally near zero, but never negative. An UNCONSTRAINED quadratic
    fit to var_i directly has no way to know that -- with 30-40 years of
    data and a two-bend-allowed (quadratic) curve, it's easy for the fitted
    curve to be pulled negative somewhere in the record (most often near an
    edge, where leverage is highest -- see the module docstring's LEAVE-ONE-
    YEAR-OUT CROSS-VALIDATION section for a related leverage discussion),
    which is physically meaningless (variance(t) then gets used as a
    divisor in slope(t,x) = covariance(t,x)/variance(t) -- see
    modulated_slope_at_time()) and produces nonsensical, sign-flipped
    patterns right where it happens.

    FIX: fit ln(var_i) ~ [1, t, t^2, ...] (up to t^degree) by ordinary
    least squares instead of var_i itself, and evaluate variance(t) =
    exp(design_t @ log_var_coeffs) -- an exponential of any real number is
    always strictly positive, so
    this can NEVER go negative, including when extrapolated slightly beyond
    the fitted t-range. Values are floored at _LOG_VARIANCE_FLOOR (1e-12)
    before taking the log, since var_i can be exactly 0.0 in principle
    (predictor_i == 0 at some timestep) and ln(0) is undefined.

    RETRANSFORMATION BIAS (why this function ALSO returns a `smear_factor`,
    not just `log_var_coeffs`): fitting in log space and then naively
    exponentiating the fitted value does NOT recover the arithmetic mean of
    var_i -- it recovers something close to its GEOMETRIC mean instead,
    which is systematically smaller (Jensen's inequality: E[exp(Z)] >=
    exp(E[Z]) for any random variable Z, strictly so whenever Z is non-
    degenerate). For a chi-square(1)-distributed quantity specifically
    (var_i = predictor_i^2 for a standardized, roughly Gaussian predictor),
    this isn't a small effect: exp(E[ln(var_i)]) recovers only about 28% of
    E[var_i] (verified numerically against 200,000 synthetic chi-square(1)
    draws: true mean ~1.00, naive exp(mean(log(.))) ~0.28 -- matching the
    textbook chi-square(1) geometric/arithmetic mean ratio, exp(psi(1/2) +
    ln(2)) ~ 0.2802). Left uncorrected, this would silently shrink every
    fitted variance (and so inflate every fitted slope = covariance/
    variance) by roughly a factor of 3-4 relative to the old, unconstrained
    fit's scale.

    The fix is Duan (1983)'s SMEARING ESTIMATOR: after fitting in log
    space, compute the fit's own in-sample log-space residuals and set
    smear_factor = mean(exp(residuals)). The corrected estimate is then
    variance(t) = exp(design_t @ log_var_coeffs) * smear_factor. This is
    NONPARAMETRIC -- it doesn't assume the residuals are Gaussian (a
    parametric alternative, exp(residual_variance / 2), would be exact
    under that assumption but biased otherwise, and these residuals are
    not Gaussian: var_i is chi-square-shaped, so ln(var_i) is left-skewed,
    not symmetric) -- and is exact in-sample by construction: multiplying
    every fitted value by the same constant that makes the average
    residual-space correction hold across the whole fit is precisely what
    recovers the arithmetic-mean scale (verified numerically in the same
    check above: naive_estimate * smear_factor recovered the true mean to
    within Monte Carlo noise).

    ALTERNATIVES CONSIDERED AND NOT USED:
      - Gamma GLM with a log link (fit via iteratively reweighted least
        squares / maximum likelihood): the textbook-correct way to model a
        strictly-positive, right-skewed response like this, and it also
        avoids retransformation bias by construction (it fits the mean
        directly, not the mean of a transform). Not implemented here
        because it requires `statsmodels`, a new dependency this pipeline
        doesn't otherwise use (only `scipy.stats`, for the autocorrelation-
        adjusted p-value) -- worth switching to if a future user of this
        script already has statsmodels available and wants the more
        rigorous heteroscedasticity-aware weighting.
      - variance(t) = (a + b*t)^2 + c^2 (sum-of-squares parametrization):
        non-negative by construction with no log/retransformation issue at
        all, but structurally CONVEX-only (a parabola in t always opening
        upward) -- it cannot represent a variance curve that rises then
        falls (or vice versa) over the record, which the log-polynomial fit
        (and the original unconstrained quadratic fit) can. Rejected as
        too restrictive a shape for an exploratory diagnostic like this one.

    Returns (log_var_coeffs, smear_factor): log_var_coeffs is (degree+1,)
    [intercept, linear, quadratic, ...] in LOG space (NOT variance units --
    evaluate with np.exp(design_t @ log_var_coeffs), never design_t @
    log_var_coeffs directly), all-NaN (and smear_factor = nan) under the
    same fewer-than-degree+2-valid-rows condition _fit_quadratic_in_time_1d()
    uses. Every downstream consumer reads len(log_var_coeffs) rather than
    assuming 3, so this degree is self-describing to callers.
    """
    floored = np.where(np.isnan(values_1d), np.nan, np.maximum(values_1d, _LOG_VARIANCE_FLOOR))
    with np.errstate(divide="ignore"):
        log_values = np.log(floored)
    log_var_coeffs = _fit_quadratic_in_time_1d(t_months, log_values, degree=degree)
    if np.any(np.isnan(log_var_coeffs)):
        return log_var_coeffs, np.nan

    valid = ~np.isnan(log_values)
    design_valid = _poly_design_1d(t_months[valid], degree + 1)
    residuals = log_values[valid] - design_valid @ log_var_coeffs
    smear_factor = float(np.mean(np.exp(residuals)))
    return log_var_coeffs, smear_factor


def modulation_regression_map_by_month(
    predictor: pd.Series,
    sst_anom_2d: np.ndarray,
    sst_time: pd.DatetimeIndex,
    epoch: pd.Timestamp,
    window_radius: int = MONTH_WINDOW_RADIUS,
    area_weights: np.ndarray | None = None,
    exclude_years: set[int] | None = None,
    store_variance_debug: bool = False,
    variance_fit_degree: int = VARIANCE_FIT_DEGREE,
    cov_fit_degree: int = COV_FIT_DEGREE,
) -> dict[int, dict]:
    """Modulation-regression analog of the main script's
    regression_map_by_month(): for each calendar month m, pools the same
    centered `2*window_radius+1`-month window (see m._month_window()),
    then -- instead of collapsing the window into one static slope -- fits
    the covariance array product (predictor_i * SST_anomaly_i, per grid
    cell) as a degree-`cov_fit_degree` polynomial function of `t_months`
    elapsed since `epoch`, and the variance array product (predictor_i *
    predictor_i) as a degree-`variance_fit_degree` polynomial function of
    the same (see the module docstring's METHOD, VARIANCE FIT POLYNOMIAL
    DEGREE, and COVARIANCE FIT POLYNOMIAL DEGREE sections -- the two
    degrees are independent of each other).

    `predictor` should be STANDARDIZED (unit std) exactly like every other
    predictor fed through step 1 elsewhere in this pipeline, so the
    resulting pattern stays in "degC per 1 predictor-std" units (here, an
    "instantaneous" version of that at each t).

    If `area_weights` (an (n_grid,) array, e.g. from _area_weights()) is
    given, the fitted covariance-coefficient map is re-centered so its own
    area-weighted spatial mean is exactly zero AT EVERY t (see
    _remove_area_weighted_mean_2d() and the module docstring's REMOVING
    THE AREA-WEIGHTED GLOBAL MEAN section) before being returned -- so
    every downstream consumer (modulated_slope_at_time(),
    project_onto_modulated_monthly_patterns()) automatically sees the
    demeaned version. Pass None to skip this (the raw fitted pattern,
    global mean and all).

    `exclude_years`, if given, drops every predictor value whose calendar
    YEAR is in that set before anything else -- same meaning as the main
    script's regression_map_by_month()'s own `exclude_years`, and used the
    same way here by project_onto_modulated_monthly_patterns_loyo() to
    diagnose a held-out year's quadratic-in-time curves from every OTHER
    year's data only (see the module docstring's LEAVE-ONE-YEAR-OUT
    CROSS-VALIDATION section for why the resulting curve's own fitted
    t-range shifting matters more here than in the static case).

    If `store_variance_debug` is True, each month's dict also carries
    "variance_t_months" ((n,) float array) and "variance_samples" ((n,)
    float array) -- the EXACT `t_months`/`prod_var` arrays that month's
    log-quadratic variance fit was computed from (prod_var = predictor_i^2
    after the same mean-centering the fit itself uses). This is for
    plot_region_variance_fit_diagnostic() (see the module docstring's
    VARIANCE FIT DIAGNOSTIC PLOTS section) -- a scatter of the actual
    squared-predictor values against time, with the fitted curve
    superimposed, to visually and numerically check how well the
    intercept/linear/quadratic terms track the real data rather than just
    trusting the fit blindly. Off by default (False) since it roughly
    doubles each month's dict size by keeping the raw per-timestep arrays
    around (harmless for a one-off diagnostic call, wasteful for the
    LOYO pathway's ~N_YEARS refits, which never pass it).

    Returns {month: {"cov_coeffs": (n_grid, cov_fit_degree+1),
    "log_var_coeffs": (variance_fit_degree+1,), "log_var_smear": float,
    "window_months": [int, ...], "n_common": int, "t_min": float,
    "t_max": float, ["variance_t_months": (n,), "variance_samples":
    (n,)]}} -- "log_var_coeffs"/"log_var_smear" are the variance fit's
    coefficients and bias-correction factor (see _fit_log_quadratic_in_
    time_1d()); evaluate variance(t) as exp(design_t @ log_var_coeffs) *
    log_var_smear (build design_t with _poly_design_1d(t,
    len(log_var_coeffs)), never assume 3 terms), never design_t @
    log_var_coeffs alone. Similarly, evaluate the covariance pattern at a
    given t as design_t @ cov_coeffs.T, with design_t built from
    _poly_design_1d(t, cov_coeffs.shape[1]) -- never assume 3 terms there
    either, now that cov_fit_degree is configurable (see
    modulated_slope_at_time() and project_onto_modulated_monthly_
    patterns(), the two consumers that do this). "t_min"/"t_max" are the
    earliest/latest `t_months` value actually used to fit that month,
    i.e. the extrapolation-free range the resulting polynomial should be
    evaluated within. The last two keys are present only when
    `store_variance_debug` is True.
    """
    if exclude_years:
        keep = ~np.isin(predictor.index.year.to_numpy(), list(exclude_years))
        predictor = predictor[keep]
    months = predictor.index.month.to_numpy()
    result: dict[int, dict] = {}
    for month in range(1, 13):
        window_months = m._month_window(month, window_radius)
        predictor_m = predictor[np.isin(months, window_months)]
        if predictor_m.empty:
            continue
        common_idx = predictor_m.index.intersection(sst_time)
        pred_aligned = predictor_m.reindex(common_idx).to_numpy(dtype=float)
        valid_pred = ~np.isnan(pred_aligned)
        pred_aligned = pred_aligned[valid_pred]
        common_idx = common_idx[valid_pred]
        if len(common_idx) < 10:
            continue

        time_pos = sst_time.get_indexer(common_idx)
        sst_rows = sst_anom_2d[time_pos, :]
        t_months = _months_elapsed(common_idx, epoch)

        # Mean-center exactly like regression_map()/_vectorized_ols_columns()
        # do for the static slope -- a single scalar mean for the predictor
        # and a per-grid-cell mean for SST, ignoring NaN (land) rows.
        x_centered = pred_aligned - pred_aligned.mean()
        valid_y = ~np.isnan(sst_rows)
        n_valid_y = valid_y.sum(axis=0)
        y_filled = np.where(valid_y, sst_rows, 0.0)
        with np.errstate(invalid="ignore", divide="ignore"):
            y_mean = np.where(
                n_valid_y > 0, y_filled.sum(axis=0) / np.where(n_valid_y > 0, n_valid_y, 1), np.nan
            )
        y_centered = np.where(valid_y, y_filled - y_mean[None, :], np.nan)

        prod_cov = x_centered[:, None] * y_centered  # (n, n_grid), NaN at land
        prod_var = x_centered ** 2                    # (n,), no spatial dimension

        cov_coeffs = _fit_quadratic_in_time_2d(t_months, prod_cov, degree=cov_fit_degree)
        log_var_coeffs, log_var_smear = _fit_log_quadratic_in_time_1d(
            t_months, prod_var, degree=variance_fit_degree
        )

        if area_weights is not None:
            cov_coeffs = _remove_area_weighted_mean_2d(cov_coeffs, area_weights)

        result[month] = {
            "cov_coeffs": cov_coeffs,
            "log_var_coeffs": log_var_coeffs,
            "log_var_smear": log_var_smear,
            "window_months": window_months,
            "n_common": len(common_idx),
            "t_min": float(t_months.min()),
            "t_max": float(t_months.max()),
        }
        if store_variance_debug:
            result[month]["variance_t_months"] = t_months
            result[month]["variance_samples"] = prod_var
    return result


def modulated_slope_at_time(
    patterns_by_month: dict[int, dict],
    t: float,
    amplitude_constrained: bool = False,
    area_weights: np.ndarray | None = None,
    constraint_power: int = 2,
) -> dict[int, np.ndarray]:
    """Evaluate covariance(t)/variance(t) at a single time `t` (in the
    same `t_months`-since-`epoch` units modulation_regression_map_by_month()
    used), for every calendar month present. Returns {month: (n_grid,)
    slope array} -- the same shape the main script's plot_region_
    regression_by_month() expects. A month is omitted if its log-variance
    fit is invalid (fit failed, or the smearing factor is non-finite -- see
    _fit_log_quadratic_in_time_1d()) or the bias-corrected variance
    evaluates non-finite/non-positive at `t` (only possible from numeric
    overflow of the exponential well outside modulation_regression_map_
    by_month()'s "t_min"/"t_max" -- the log-quadratic fit itself can never
    evaluate negative).

    If `amplitude_constrained` is True (this fork's addition -- see the
    module docstring's THE FIX section), the raw covariance pattern
    cov_coeffs@design_cov_t is passed through _apply_amplitude_
    constraint() before dividing by var_val, so the returned slope map's
    own amplitude scales exactly with variance(t) rather than with
    whatever the independently-fit cov_coeffs happens to produce that
    month. `area_weights` is used for that constraint's own area-weighted
    spatial std (see _spatial_std_weighted()) -- pass the SAME array used
    to fit `patterns_by_month` for consistency, though it need not be
    identical (a mismatch only affects the std's weighting, not validity).
    """
    out: dict[int, np.ndarray] = {}
    for month, p in patterns_by_month.items():
        log_var_coeffs = p["log_var_coeffs"]
        log_var_smear = p["log_var_smear"]
        if np.any(np.isnan(log_var_coeffs)) or not np.isfinite(log_var_smear):
            continue
        # Both design matrices are built from each array's OWN fitted
        # width (cov_coeffs.shape[1], len(log_var_coeffs)) rather than
        # assumed -- the covariance fit's degree (COV_FIT_DEGREE) and the
        # variance fit's degree (VARIANCE_FIT_DEGREE) are independent and
        # may differ.
        design_cov_t = _poly_design_1d(t, p["cov_coeffs"].shape[1])
        design_var_t = _poly_design_1d(t, len(log_var_coeffs))
        with np.errstate(over="ignore"):
            var_val = float(np.exp(design_var_t @ log_var_coeffs) * log_var_smear)
        if not np.isfinite(var_val) or var_val <= 0:
            continue
        cov_vals = p["cov_coeffs"] @ design_cov_t
        if amplitude_constrained:
            cov_vals = _apply_amplitude_constraint(cov_vals, var_val, area_weights, power=constraint_power)
        out[month] = cov_vals / var_val
    return out


def project_onto_modulated_monthly_patterns(
    patterns_by_month: dict[int, dict],
    sst_anom_2d_proj: np.ndarray,
    sst_time: pd.DatetimeIndex,
    epoch: pd.Timestamp,
    amplitude_constrained: bool = False,
    area_weights: np.ndarray | None = None,
    constraint_power: int = 2,
    restrict_mask: np.ndarray | None = None,
) -> np.ndarray:
    """Modulation-regression analog of the main script's project_onto_
    monthly_patterns(): at every timestep t_i, projects that timestep's
    own SST anomaly row onto the pattern evaluated AT t_i itself (never a
    neighboring timestep's), using that calendar month's own covariance/
    variance polynomials -- see the module docstring's derivation of
    PC(t) = variance(t) * N(t) / D(t).

    Returns (n_time,) PC_modulated array, NaN wherever a timestep's
    calendar month is missing from `patterns_by_month`, that month's log-
    variance fit is invalid (fit failed, or a non-finite smearing factor),
    or the bias-corrected variance evaluates non-finite/non-positive at
    that timestep's own t (printed as a one-line count per month -- with
    the log-quadratic fit this is only possible from numeric overflow of
    the exponential well outside the fitted range, not from the fit
    itself going negative).

    If `amplitude_constrained` is True (this fork's addition -- see the
    module docstring's THE FIX section), `pattern_rows` (the raw,
    independently-per-cell-fit covariance pattern evaluated at each row's
    own t) is passed through _apply_amplitude_constraint() -- using that
    SAME row's own `var_rows` value -- before computing N(t)/D(t), so the
    reconstructed PC(t)'s amplitude is tied to variance(t) rather than to
    the raw pattern's own (possibly noisy) aggregate spatial strength that
    month. `restrict_mask` ((n_grid,) bool, True = include), if given, limits
    the sums N(t) and D(t) to those grid cells (tropical-only projection); it is
    applied AFTER the amplitude constraint, so the constraint itself (global
    spatial std) and the variance are unaffected. Everything downstream (the final `var_rows * numer/denom`
    re-multiplication included) is UNCHANGED -- only which pattern feeds
    N(t)/D(t) differs. `area_weights` -- see modulated_slope_at_time()'s
    own note on this parameter.
    """
    n_time = sst_anom_2d_proj.shape[0]
    pc = np.full(n_time, np.nan)
    months = sst_time.month.to_numpy()
    t_full = _months_elapsed(sst_time, epoch)

    for month, p in patterns_by_month.items():
        rows = months == month
        if not np.any(rows):
            continue
        log_var_coeffs = p["log_var_coeffs"]
        log_var_smear = p["log_var_smear"]
        cov_coeffs = p["cov_coeffs"]
        if np.any(np.isnan(log_var_coeffs)) or not np.isfinite(log_var_smear):
            continue

        t_rows = t_full[rows]
        # Both design matrices are built from each array's OWN fitted
        # width (cov_coeffs.shape[1], len(log_var_coeffs)) -- the
        # covariance fit's degree (COV_FIT_DEGREE) and the variance fit's
        # degree (VARIANCE_FIT_DEGREE) are independent and may differ, so
        # these are built separately, not shared.
        design_rows_cov = _poly_design_1d(t_rows, cov_coeffs.shape[1])
        pattern_rows = design_rows_cov @ cov_coeffs.T   # (n_rows, n_grid) -- N(t)'s per-cell terms
        design_rows_var = _poly_design_1d(t_rows, len(log_var_coeffs))
        with np.errstate(over="ignore"):
            var_rows = np.exp(design_rows_var @ log_var_coeffs) * log_var_smear  # (n_rows,)

        if amplitude_constrained:
            pattern_rows = _apply_amplitude_constraint(pattern_rows, var_rows, area_weights, power=constraint_power)

        sst_rows = sst_anom_2d_proj[rows, :]
        valid = (~np.isnan(pattern_rows)) & (~np.isnan(sst_rows))
        if restrict_mask is not None:
            valid &= np.asarray(restrict_mask, dtype=bool)[None, :]
        pat = np.where(valid, pattern_rows, 0.0)
        dat = np.where(valid, sst_rows, 0.0)
        numer = (pat * dat).sum(axis=1)          # N(t)
        denom = (valid * pat ** 2).sum(axis=1)   # D(t)

        with np.errstate(invalid="ignore", divide="ignore"):
            pc_rows = var_rows * numer / denom
        bad_var = ~np.isfinite(var_rows) | (var_rows <= 0)
        pc_rows = np.where(bad_var | (denom == 0), np.nan, pc_rows)

        n_bad = int(np.sum(bad_var))
        if n_bad:
            print(f"    [modulation projection] month {month}: variance polynomial "
                  f"non-finite/non-positive at {n_bad}/{len(t_rows)} timesteps "
                  "(log-space fit over/underflowed outside its well-behaved range) "
                  "-- left as NaN there")

        pc[np.flatnonzero(rows)] = pc_rows

    return pc


# --------------------------------------------------------------------------
# Leave-one-year-out cross-validation
# --------------------------------------------------------------------------


def _modulation_loyo_cache_key(
    predictor_std: pd.Series,
    window_radius: int,
    buffer_years: int,
    area_weights: np.ndarray | None,
    variance_fit_degree: int = VARIANCE_FIT_DEGREE,
    cov_fit_degree: int = COV_FIT_DEGREE,
    amplitude_constrained: bool = False,
    epoch: pd.Timestamp = EPOCH,
    constraint_powers: tuple[int, ...] = (2,),
    tropical_mask: np.ndarray | None = None,
) -> str:
    """Hash everything that would change project_onto_modulated_monthly_
    patterns_loyo()'s result for one WWV threshold series -- same purpose
    and same fields as the main script's own _loyo_cache_key(), plus
    whether/which area weighting was applied (this script's own addition,
    not present in the static case), both fit degrees (so flipping
    VARIANCE_FIT_DEGREE or COV_FIT_DEGREE, e.g. 2 -> 3 to try a cubic,
    gets its own cache entry instead of silently reusing a stale result
    fit at a different degree -- see the module docstring's VARIANCE FIT
    POLYNOMIAL DEGREE and COVARIANCE FIT POLYNOMIAL DEGREE sections), and
    whether the amplitude-constrained reconstruction (this fork's own
    addition -- see the module docstring's THE FIX section) was used,
    since that produces a genuinely different PC_loyo(t) series from the
    same fit. Deliberately does NOT hash the SST field itself, matching
    the main script's own _loyo_cache_key() -- the ERSST file and WWV
    CSVs come from the same fixed pipeline paths, so in practice they
    don't change independently of the predictor.
    """
    h = hashlib.sha256()
    h.update(str(_MODULATION_LOYO_CACHE_SCHEMA_VERSION).encode())
    h.update(str(window_radius).encode())
    h.update(str(buffer_years).encode())
    h.update(str(variance_fit_degree).encode())
    h.update(str(cov_fit_degree).encode())
    h.update(str(pd.Timestamp(epoch)).encode())
    h.update(str(TIME_SCALE_MONTHS).encode())
    h.update(str(amplitude_constrained).encode())
    if amplitude_constrained:
        # Only the constrained pathway's result depends on the power(s); the
        # original pathway's key is deliberately unaffected by this switch.
        h.update(str(_constraint_powers(constraint_powers)).encode())
    if tropical_mask is not None:
        h.update(b"tropical_projection")
        h.update(np.asarray(tropical_mask, dtype=bool).tobytes())
    else:
        h.update(b"no_tropical_projection")
    h.update(predictor_std.index.to_numpy().tobytes())
    h.update(predictor_std.to_numpy(dtype=float).tobytes())
    if area_weights is not None:
        h.update(b"area_weighted")
        h.update(area_weights.tobytes())
    else:
        h.update(b"no_area_weighting")
    return h.hexdigest()


def project_onto_modulated_monthly_patterns_loyo(
    predictor: pd.Series,
    sst_anom_2d: np.ndarray,
    sst_time: pd.DatetimeIndex,
    epoch: pd.Timestamp,
    window_radius: int = MONTH_WINDOW_RADIUS,
    buffer_years: int = LOYO_BUFFER_YEARS,
    area_weights: np.ndarray | None = None,
    progress_label: str | None = None,
    progress_every: int = 10,
    variance_fit_degree: int = VARIANCE_FIT_DEGREE,
    cov_fit_degree: int = COV_FIT_DEGREE,
    amplitude_constrained: bool = False,
    constraint_powers: tuple[int, ...] = (2,),
    tropical_mask: np.ndarray | None = None,
) -> dict:
    """Leave-one-YEAR-out cross-validated version of the modulation
    regression, structurally mirroring the main script's own project_onto_
    monthly_patterns_loyo(): for every calendar year Y present in
    `sst_time`, refits EVERY calendar month's quadratic-in-time covariance/
    variance curves using every OTHER year's data (modulation_regression_
    map_by_month(..., exclude_years={Y-buffer_years..Y+buffer_years})),
    then evaluates and projects ONLY year Y's own SST rows through that
    Y-excluded fit (each row still projected through its own calendar
    month's pattern, evaluated at that row's own t -- never a neighboring
    month's or a neighboring timestep's) -- so every output timestep is a
    genuinely out-of-sample projection: the year it comes from never
    contributed to the curve fit used to build it.

    Both diagnosis and projection use the SAME `sst_anom_2d` field, per
    this script's own convention (see the module docstring's note on why
    the earlier SST-trend-retained-for-step-1 design was dropped) -- unlike
    the main script's LOYO, which splits diagnosis/projection fields, this
    one doesn't need to.

    EXTRAPOLATION DIAGNOSTIC (see the module docstring's LEAVE-ONE-YEAR-OUT
    CROSS-VALIDATION section): excluding year Y doesn't just remove a few
    points from the fit -- for a year near either end of the record, it
    also SHRINKS that fold's own fitted t-range, since the training data
    closest to that edge is exactly what got excluded. modulation_
    regression_map_by_month() reports each calendar month's own fitted
    `t_min`/`t_max`; this function checks, for every row it evaluates,
    whether that row's own t falls inside its fold's `[t_min, t_max]` for
    that calendar month, and if not, how far outside (in months) -- a
    fold-fit quadratic evaluated outside its own training range is
    extrapolating, not interpolating, and that risk concentrates
    structurally at the record's edges (higher OLS leverage there for a
    quadratic-in-time fit -- see the module docstring).

    `constraint_powers` (used only when `amplitude_constrained`): which
    variance powers (1 and/or 2) to project through each fold's single
    refit; the result then also carries "pc_loyo_by_power" ({power: PC
    array}) and "pc_loyo" is the first power's.

    `tropical_mask`, if given, also projects each held-out year through the same
    fold fit with only those grid cells in N and D (no extra refits); returned as
    "pc_loyo_tropical" (and, when `amplitude_constrained`, "pc_loyo_tropical_by_power").

    Returns a dict: {"pc_loyo": (n_time,) PC_modulated_loyo array, aligned
    with `sst_time`, NaN wherever a year had no predictor coverage to
    diagnose from or its calendar month's fold fit failed;
    "extrapolation_months": (n_time,) array, 0.0 where that row's own t was
    within its fold's fitted range, otherwise the distance in months
    beyond it, NaN wherever "pc_loyo" is also NaN; "fold_t_range_by_year":
    {year: (t_min, t_max)} -- each fold's own OVERALL fitted t-range
    (min/max across that fold's 12 calendar months), for inspecting how
    much a given year's exclusion shrank the training range}.
    """
    n_time = len(sst_time)
    powers = _constraint_powers(constraint_powers) if amplitude_constrained else (2,)
    pc_loyo = np.full(n_time, np.nan)
    pc_loyo_by_power = {p: np.full(n_time, np.nan) for p in powers} if amplitude_constrained else {}
    pc_loyo_tropical = np.full(n_time, np.nan) if (tropical_mask is not None and not amplitude_constrained) else None
    pc_loyo_tropical_by_power = (
        {p: np.full(n_time, np.nan) for p in powers} if (tropical_mask is not None and amplitude_constrained) else None
    )
    extrapolation_months = np.full(n_time, np.nan)
    fold_t_range_by_year: dict[int, tuple[float, float]] = {}

    sst_years = sst_time.year.to_numpy()
    # Fold years are restricted to years the PREDICTOR actually has data in,
    # not every year present in `sst_time` -- ERSST's own SST record runs
    # 1854-present, far longer than most predictors' (e.g. WWV, 1979/1980-
    # present) coverage. modulation_regression_map_by_month()'s own
    # exclude_years logic only ever drops predictor rows before fitting, so
    # "excluding" a year with no predictor data in it changes nothing -- it
    # would just refit the exact same curves as every other such year, for
    # no benefit. Restricting the loop to years with real predictor
    # coverage is a pure speed improvement -- doubly so here, since this
    # fork runs this same loop twice (original + amplitude-constrained
    # pathways): a predictor-free year's PC_loyo output is never used
    # downstream anyway, since the skill regression that consumes pc_loyo
    # only ever looks at rows where the real predictor also has a value.
    predictor_years = np.unique(predictor.dropna().index.year.to_numpy())
    years = np.intersect1d(np.unique(sst_years), predictor_years)

    for i, year in enumerate(years):
        exclude_years = {int(year) + off for off in range(-buffer_years, buffer_years + 1)}
        patterns_excl = modulation_regression_map_by_month(
            predictor, sst_anom_2d, sst_time, epoch,
            window_radius=window_radius, area_weights=area_weights, exclude_years=exclude_years,
            variance_fit_degree=variance_fit_degree, cov_fit_degree=cov_fit_degree,
        )
        if not patterns_excl:
            continue

        rows_year = sst_years == year
        if not np.any(rows_year):
            continue
        sst_year = sst_anom_2d[rows_year, :]
        time_year = sst_time[rows_year]
        if amplitude_constrained:
            # One fold refit (patterns_excl) feeds EVERY requested power.
            for p_ in powers:
                pc_loyo_by_power[p_][rows_year] = project_onto_modulated_monthly_patterns(
                    patterns_excl, sst_year, time_year, epoch,
                    amplitude_constrained=True, area_weights=area_weights, constraint_power=p_,
                )
            pc_loyo[rows_year] = pc_loyo_by_power[powers[0]][rows_year]
            if pc_loyo_tropical_by_power is not None:
                for p_ in powers:
                    pc_loyo_tropical_by_power[p_][rows_year] = project_onto_modulated_monthly_patterns(
                        patterns_excl, sst_year, time_year, epoch,
                        amplitude_constrained=True, area_weights=area_weights, constraint_power=p_,
                        restrict_mask=tropical_mask,
                    )
        else:
            pc_loyo[rows_year] = project_onto_modulated_monthly_patterns(
                patterns_excl, sst_year, time_year, epoch,
                amplitude_constrained=False, area_weights=area_weights,
            )
            if pc_loyo_tropical is not None:
                pc_loyo_tropical[rows_year] = project_onto_modulated_monthly_patterns(
                    patterns_excl, sst_year, time_year, epoch,
                    amplitude_constrained=False, area_weights=area_weights, restrict_mask=tropical_mask,
                )

        t_year = _months_elapsed(time_year, epoch)
        months_year = time_year.month.to_numpy()
        ext = np.full(len(t_year), np.nan)
        for j, (t_j, mo) in enumerate(zip(t_year, months_year)):
            p = patterns_excl.get(int(mo))
            if p is None:
                continue
            if t_j < p["t_min"]:
                ext[j] = p["t_min"] - t_j
            elif t_j > p["t_max"]:
                ext[j] = t_j - p["t_max"]
            else:
                ext[j] = 0.0
        extrapolation_months[np.flatnonzero(rows_year)] = ext

        fold_t_range_by_year[int(year)] = (
            min(p["t_min"] for p in patterns_excl.values()),
            max(p["t_max"] for p in patterns_excl.values()),
        )

        if progress_label and progress_every and (i + 1) % progress_every == 0:
            print(f"    {progress_label}: LOYO fold {i + 1}/{len(years)} (year {int(year)}) done")

    out = {
        "pc_loyo": pc_loyo,
        "extrapolation_months": extrapolation_months,
        "fold_t_range_by_year": fold_t_range_by_year,
    }
    if amplitude_constrained:
        # {power: (n_time,) PC array}; "pc_loyo" above is the first power's.
        out["pc_loyo_by_power"] = pc_loyo_by_power
    if pc_loyo_tropical is not None:
        out["pc_loyo_tropical"] = pc_loyo_tropical
    if pc_loyo_tropical_by_power is not None:
        out["pc_loyo_tropical_by_power"] = pc_loyo_tropical_by_power
    return out


# --------------------------------------------------------------------------
# Plotting: modulated vs. static cumulative reconstruction
# --------------------------------------------------------------------------


def plot_region_modulated_vs_static_cumulative(
    curves_by_threshold: dict[int, dict[str, pd.Series]],
    skill_by_threshold: dict[int, dict],
    region_code: str,
    output_dir: Path,
    extrapolated_years_by_threshold: dict[int, set[int]] | None = None,
) -> Path:
    """One figure per region: one panel per temperature threshold, showing
    the real cumulative WWV tendency ('actual', solid black) against up to
    four implied reconstructions, all integrating the slope term only (no
    intercept -- see the main script's build_implied_cumulative()):
      - 'modulated' (solid blue): this script's time-varying-pattern
        reconstruction, IN-SAMPLE.
      - 'modulated_loyo' (solid purple): the SAME pathway, but leave-one-
        year-out CROSS-VALIDATED (see project_onto_modulated_monthly_
        patterns_loyo()) -- the one directly, fairly comparable to the two
        static LOYO curves below.
      - 'trend_retained' (dashed green): the main script's own static
        WWV-trend-retained-pattern LOYO reconstruction, loaded back from
        ersst_cumulative_reconstruction.csv.
      - 'sst_trend_retained' (dashed orange): the main script's own static
        SST-trend-retained-pattern LOYO reconstruction, same source --
        the pathway most directly comparable to this one (same SST field,
        same WWV tendency), just without the time-varying pattern.

    `curves_by_threshold[threshold]` must have key "actual" plus whichever
    of "modulated"/"modulated_loyo"/"trend_retained"/"sst_trend_retained"
    are available (a static column missing from the CSV -- e.g. the main
    script hasn't been re-run since a change -- simply omits that line
    rather than failing). `skill_by_threshold[threshold]` is
    {"in_sample": <fit dict>, "loyo": <fit dict> or None} -- the modulated
    pathway's own regress_timeseries()-style fits, used for the panel
    title (the static curves' own r^2 is already reported by the main
    script's own figures and isn't repeated here).

    `extrapolated_years_by_threshold`, if given, is {threshold: {year,
    ...}} -- calendar years where 'modulated_loyo' evaluated at least one
    row using a fold fit whose own t-range didn't cover that row (genuine
    extrapolation, not interpolation -- see project_onto_modulated_
    monthly_patterns_loyo()'s EXTRAPOLATION DIAGNOSTIC and the module
    docstring's LEAVE-ONE-YEAR-OUT CROSS-VALIDATION section). Each such
    year is shaded on its panel as a light vertical band, so instability
    concentrated at the record's edges is visible on the figure itself
    rather than only in a CSV column.

    NOTE ON FAIRNESS: 'modulated' is an IN-SAMPLE reconstruction, while
    'modulated_loyo', 'trend_retained', and 'sst_trend_retained' are all
    leave-one-year-out CROSS-VALIDATED -- so 'modulated' matching 'actual'
    more closely than the three LOYO curves manage is not, by itself,
    evidence the time-varying pattern is more skillful; some of that gap
    is simply in-sample vs. out-of-sample. 'modulated_loyo' vs. the two
    static LOYO curves is the fair, apples-to-apples comparison.
    """
    thresholds = sorted(curves_by_threshold.keys())
    pretty_region = m._prettify_region(region_code)
    extrapolated_years_by_threshold = extrapolated_years_by_threshold or {}

    ncols = 2 if len(thresholds) > 1 else 1
    nrows = (len(thresholds) + ncols - 1) // ncols
    row_height = 3.8

    fig, axes = plt.subplots(nrows, ncols, figsize=(6.5 * ncols, row_height * nrows), dpi=150, squeeze=False)
    axes_flat = axes.flatten()
    fig.patch.set_facecolor(m.CHART_SURFACE)

    line_specs = [
        ("modulated", MODULATED_COLOR, (0, ()), 1.8, "Modulated, in-sample"),
        ("modulated_loyo", MODULATED_LOYO_COLOR, (0, ()), 1.5, "Modulated, LOYO cross-validated"),
        ("trend_retained", STATIC_TREND_RETAINED_COLOR, (0, (6, 3)), 1.5,
         "Static, WWV-trend-retained pattern (LOYO)"),
        ("sst_trend_retained", STATIC_SST_TREND_RETAINED_COLOR, (0, (2, 2)), 1.5,
         "Static, SST-trend-retained pattern (LOYO)"),
    ]

    any_extrapolation_shaded = False
    for idx, threshold in enumerate(thresholds):
        row, col = divmod(idx, ncols)
        ax = axes_flat[idx]
        ax.set_facecolor(m.CHART_SURFACE)
        curves = curves_by_threshold[threshold]

        ax.xaxis.set_major_locator(mdates.YearLocator(base=5))
        ax.xaxis.set_major_formatter(mdates.DateFormatter("%Y"))
        ax.xaxis.set_minor_locator(mdates.YearLocator(base=1))
        ax.grid(True, which="major", axis="both", color=m.GRIDLINE, linewidth=0.8, zorder=0)
        ax.set_axisbelow(True)
        for spine in ax.spines.values():
            spine.set_color(m.AXIS_LINE)
        ax.spines["top"].set_visible(False)
        ax.spines["right"].set_visible(False)
        ax.tick_params(axis="y", which="major", colors=m.INK_SECONDARY, labelsize=8)
        ax.tick_params(axis="x", which="major", colors=m.INK_SECONDARY, labelsize=8,
                        direction="in", length=5, labelbottom=(row == nrows - 1))
        ax.tick_params(axis="x", which="minor", colors=m.AXIS_LINE, direction="in", length=3)
        ax.axhline(0.0, color=m.AXIS_LINE, linewidth=1.0, zorder=1)

        # Shade calendar years where the LOYO fold's own fitted t-range
        # didn't cover that year -- genuine extrapolation, concentrated at
        # the record's edges (see the module docstring). Drawn first, at
        # zorder=0, so the curves plot on top of it.
        for year in sorted(extrapolated_years_by_threshold.get(threshold, set())):
            ax.axvspan(pd.Timestamp(f"{year}-01-01"), pd.Timestamp(f"{year + 1}-01-01"),
                       color=MODULATED_LOYO_COLOR, alpha=0.10, zorder=0, linewidth=0)
            any_extrapolation_shaded = True

        actual = curves["actual"]
        ax.plot(actual.index, actual.to_numpy(), color=m.INK_PRIMARY,
                 linewidth=1.8, solid_capstyle="round", zorder=4)
        for key, color, linestyle, lw, _label in line_specs:
            if key not in curves:
                continue
            series = curves[key]
            ax.plot(series.index, series.to_numpy(), color=color, linewidth=lw,
                     linestyle=linestyle, zorder=3)
        m.add_volcano_markers(ax)

        if row == nrows - 1:
            ax.set_xlabel("Date", color=m.INK_SECONDARY, fontsize=9)
        if col == 0:
            ax.set_ylabel("Cumulative tendency (km³)", color=m.INK_SECONDARY, fontsize=9)

        fits = skill_by_threshold.get(threshold) or {}
        fit_in_sample = fits.get("in_sample")
        fit_loyo = fits.get("loyo")
        title_lines = [f"({chr(ord('a') + idx)}) > {threshold}°C"]
        if fit_in_sample is not None:
            title_lines.append(f"in-sample R² = {fit_in_sample['r2'] * 100:.1f}% "
                                f"(p = {fit_in_sample['pvalue']:.1e}, n = {fit_in_sample['n']})")
        if fit_loyo is not None:
            title_lines.append(f"LOYO R² = {fit_loyo['r2'] * 100:.1f}% "
                                f"(p = {fit_loyo['pvalue']:.1e}, n = {fit_loyo['n']})")
        ax.set_title("\n".join(title_lines), fontsize=10, color=m.INK_PRIMARY, loc="left",
                     pad=6, linespacing=1.4)

    for idx in range(len(thresholds), len(axes_flat)):
        axes_flat[idx].axis("off")

    legend_handles = [
        Line2D([0], [0], color=m.INK_PRIMARY, linewidth=1.8, label="Actual (undetrended tendency)"),
    ]
    for key, color, linestyle, lw, label in line_specs:
        if any(key in curves_by_threshold[t] for t in thresholds):
            legend_handles.append(Line2D([0], [0], color=color, linewidth=lw, linestyle=linestyle, label=label))
    if m.SHOW_VOLCANIC_MARKERS:
        legend_handles.append(m.volcano_legend_handle())
    if any_extrapolation_shaded:
        legend_handles.append(Line2D([0], [0], color=MODULATED_LOYO_COLOR, alpha=0.25, linewidth=8,
                                      label="Year(s) where LOYO extrapolated beyond its fold's fitted range"))
    fig.legend(handles=legend_handles, loc="lower center", bbox_to_anchor=(0.5, -0.04),
               ncol=2, frameon=False, fontsize=9, labelcolor=m.INK_PRIMARY)

    fig.subplots_adjust(top=0.82, bottom=0.28, hspace=0.55)
    fig.suptitle(
        f"Cumulative WWV Tendency: Modulated (Time-Varying) vs. Static SST Pattern — {pretty_region}\n"
        "(all curves integrate the slope term only, no intercept; 'modulated_loyo' is the fair, "
        "apples-to-apples comparison against the two static LOYO curves -- see module docstring)",
        fontsize=11.5, color=m.INK_PRIMARY, fontweight="bold", y=1.0 + 0.14,
    )

    output_dir.mkdir(parents=True, exist_ok=True)
    out_path = output_dir / m.abbreviate_filename(
        f"ersst_cumulative_modulation_vs_static_{region_code.lower().replace('-', '_')}.png"
    )
    fig.savefig(out_path, facecolor=fig.get_facecolor(), bbox_inches="tight")
    if SHOW_PLOTS:
        plt.show()
    plt.close(fig)
    return out_path


# --------------------------------------------------------------------------
# Plotting: THIS FORK'S OWN comparison -- original (uncontrolled-amplitude)
# modulated reconstruction vs. amplitude-constrained modulated
# reconstruction, both against the real cumulative WWV tendency.
# --------------------------------------------------------------------------

def plot_region_constrained_vs_original_cumulative(
    curves_by_threshold: dict[int, dict[str, pd.Series]],
    skill_by_threshold: dict[int, dict],
    region_code: str,
    output_dir: Path,
    extrapolated_years_by_threshold: dict[int, set[int]] | None = None,
    domain: str = "global",
) -> Path:
    """THIS FORK'S OWN figure (not in the original script): one panel per
    temperature threshold, showing the real cumulative WWV tendency
    ('actual', solid black) against the ORIGINAL (uncontrolled-amplitude)
    modulated reconstruction and the AMPLITUDE-CONSTRAINED modulated
    reconstruction from THIS SAME run, side by side:
      - 'modulated' (solid blue): original pathway (this module's
        project_onto_modulated_monthly_patterns() with
        amplitude_constrained=False), IN-SAMPLE.
      - 'modulated_loyo' (solid purple): original pathway, LOYO
        cross-validated.
      - 'modulated_constrained' (solid crimson): amplitude-constrained
        pathway (amplitude_constrained=True -- see _apply_amplitude_
        constraint() and the module docstring's "THE FIX" section),
        IN-SAMPLE.
      - 'modulated_constrained_loyo' (solid teal): amplitude-constrained
        pathway, LOYO cross-validated.

    This is the direct empirical answer to the question motivating this
    fork: if the "cooling" episodes (negative cumulative WWV tendency)
    seen in the original modulated reconstruction are a real, ENSO-driven
    signal partially offsetting the climate-change trend, the
    amplitude-constrained curve -- which removes the uncontrolled
    pattern-amplitude-drift mechanism as a possible cause, while keeping
    the pattern's time-varying SHAPE -- should still show similar cooling
    episodes (same sign, broadly similar timing/magnitude). If instead the
    cooling was mostly an artifact of amplitude drift decoupled from
    variance(t), the constrained curve should look markedly different
    (flatter, less negative, or trending the opposite way), and the
    mitigation (using the constrained pathway in place of the original)
    is then the right call for any result that depends on that sign.

    `curves_by_threshold[threshold]` must have key "actual" plus whichever
    of "modulated"/"modulated_loyo"/"modulated_constrained"/
    "modulated_constrained_loyo" are available. `skill_by_threshold[
    threshold]` is {"in_sample": <fit dict>, "loyo": <fit dict> or None,
    "in_sample_constrained": <fit dict>, "loyo_constrained": <fit dict> or
    None} -- both pathways' own regress_timeseries()-style fits, so the
    panel title can report R²/p/n for all four curves at once.

    `extrapolated_years_by_threshold`, if given, is {threshold: {year,
    ...}} -- calendar years where EITHER LOYO pathway evaluated at least
    one row using a fold fit whose own t-range didn't cover that row (see
    project_onto_modulated_monthly_patterns_loyo()'s EXTRAPOLATION
    DIAGNOSTIC). Shaded as a light vertical band, same convention as
    plot_region_modulated_vs_static_cumulative().

    NOTE ON FAIRNESS: 'modulated' and 'modulated_constrained' are both
    IN-SAMPLE; 'modulated_loyo' and 'modulated_constrained_loyo' are both
    LOYO cross-validated. Compare in-sample to in-sample and LOYO to LOYO
    -- the in-sample vs. LOYO gap within either pathway reflects
    overfitting, not a difference between the two pathways themselves.
    """
    thresholds = sorted(curves_by_threshold.keys())
    pretty_region = m._prettify_region(region_code)
    extrapolated_years_by_threshold = extrapolated_years_by_threshold or {}

    ncols = 2 if len(thresholds) > 1 else 1
    nrows = (len(thresholds) + ncols - 1) // ncols
    row_height = 3.8

    fig, axes = plt.subplots(nrows, ncols, figsize=(6.5 * ncols, row_height * nrows), dpi=150, squeeze=False)
    axes_flat = axes.flatten()
    fig.patch.set_facecolor(m.CHART_SURFACE)

    line_specs = [
        ("modulated", MODULATED_COLOR, (0, ()), 1.8, "Original pathway, in-sample"),
        ("modulated_loyo", MODULATED_LOYO_COLOR, (0, ()), 1.5, "Original pathway, LOYO cross-validated"),
        ("modulated_constrained", CONSTRAINED_COLOR, (0, (6, 3)), 1.8,
         "Amplitude-constrained pathway, in-sample"),
        ("modulated_constrained_loyo", CONSTRAINED_LOYO_COLOR, (0, (6, 3)), 1.5,
         "Amplitude-constrained pathway, LOYO cross-validated"),
        # Tropical-domain figure only: the same LOYO fits projected on the whole globe, for comparison.
        ("modulated_loyo_global", MODULATED_LOYO_COLOR, (0, (2, 2)), 1.0, "Original, LOYO, global projection"),
        ("modulated_constrained_loyo_global", CONSTRAINED_LOYO_COLOR, (0, (2, 2)), 1.0,
         "Amplitude-constrained, LOYO, global projection"),
    ]
    if domain == "tropical":
        line_specs = [
            (k, c, ls, lw, lab if k.endswith("_global") else f"{lab}, tropical projection")
            for k, c, ls, lw, lab in line_specs
        ]

    any_extrapolation_shaded = False
    for idx, threshold in enumerate(thresholds):
        row, col = divmod(idx, ncols)
        ax = axes_flat[idx]
        ax.set_facecolor(m.CHART_SURFACE)
        curves = curves_by_threshold[threshold]

        ax.xaxis.set_major_locator(mdates.YearLocator(base=5))
        ax.xaxis.set_major_formatter(mdates.DateFormatter("%Y"))
        ax.xaxis.set_minor_locator(mdates.YearLocator(base=1))
        ax.grid(True, which="major", axis="both", color=m.GRIDLINE, linewidth=0.8, zorder=0)
        ax.set_axisbelow(True)
        for spine in ax.spines.values():
            spine.set_color(m.AXIS_LINE)
        ax.spines["top"].set_visible(False)
        ax.spines["right"].set_visible(False)
        ax.tick_params(axis="y", which="major", colors=m.INK_SECONDARY, labelsize=8)
        ax.tick_params(axis="x", which="major", colors=m.INK_SECONDARY, labelsize=8,
                        direction="in", length=5, labelbottom=(row == nrows - 1))
        ax.tick_params(axis="x", which="minor", colors=m.AXIS_LINE, direction="in", length=3)
        ax.axhline(0.0, color=m.AXIS_LINE, linewidth=1.0, zorder=1)

        # Shade calendar years where either LOYO pathway's own fitted
        # t-range didn't cover that year -- drawn first, at zorder=0, so
        # the curves plot on top of it.
        for year in sorted(extrapolated_years_by_threshold.get(threshold, set())):
            ax.axvspan(pd.Timestamp(f"{year}-01-01"), pd.Timestamp(f"{year + 1}-01-01"),
                       color=CONSTRAINED_LOYO_COLOR, alpha=0.10, zorder=0, linewidth=0)
            any_extrapolation_shaded = True

        actual = curves["actual"]
        ax.plot(actual.index, actual.to_numpy(), color=m.INK_PRIMARY,
                 linewidth=1.8, solid_capstyle="round", zorder=4)
        for key, color, linestyle, lw, _label in line_specs:
            if key not in curves:
                continue
            series = curves[key]
            ax.plot(series.index, series.to_numpy(), color=color, linewidth=lw,
                     linestyle=linestyle, zorder=3)
        m.add_volcano_markers(ax)

        if row == nrows - 1:
            ax.set_xlabel("Date", color=m.INK_SECONDARY, fontsize=9)
        if col == 0:
            ax.set_ylabel("Cumulative tendency (km³)", color=m.INK_SECONDARY, fontsize=9)

        fits = skill_by_threshold.get(threshold) or {}
        fit_in_sample = fits.get("in_sample")
        fit_loyo = fits.get("loyo")
        fit_in_sample_constrained = fits.get("in_sample_constrained")
        fit_loyo_constrained = fits.get("loyo_constrained")
        title_lines = [f"({chr(ord('a') + idx)}) > {threshold}°C"]
        if fit_in_sample is not None:
            title_lines.append(f"original in-sample R² = {fit_in_sample['r2'] * 100:.1f}% "
                                f"(p = {fit_in_sample['pvalue']:.1e}, n = {fit_in_sample['n']})")
        if fit_loyo is not None:
            title_lines.append(f"original LOYO R² = {fit_loyo['r2'] * 100:.1f}% "
                                f"(p = {fit_loyo['pvalue']:.1e}, n = {fit_loyo['n']})")
        if fit_in_sample_constrained is not None:
            title_lines.append(f"constrained in-sample R² = {fit_in_sample_constrained['r2'] * 100:.1f}% "
                                f"(p = {fit_in_sample_constrained['pvalue']:.1e}, n = {fit_in_sample_constrained['n']})")
        if fit_loyo_constrained is not None:
            title_lines.append(f"constrained LOYO R² = {fit_loyo_constrained['r2'] * 100:.1f}% "
                                f"(p = {fit_loyo_constrained['pvalue']:.1e}, n = {fit_loyo_constrained['n']})")
        ax.set_title("\n".join(title_lines), fontsize=9.5, color=m.INK_PRIMARY, loc="left",
                     pad=6, linespacing=1.4)

    for idx in range(len(thresholds), len(axes_flat)):
        axes_flat[idx].axis("off")

    legend_handles = [
        Line2D([0], [0], color=m.INK_PRIMARY, linewidth=1.8, label="Actual (undetrended tendency)"),
    ]
    for key, color, linestyle, lw, label in line_specs:
        if any(key in curves_by_threshold[t] for t in thresholds):
            legend_handles.append(Line2D([0], [0], color=color, linewidth=lw, linestyle=linestyle, label=label))
    if m.SHOW_VOLCANIC_MARKERS:
        legend_handles.append(m.volcano_legend_handle())
    if any_extrapolation_shaded:
        legend_handles.append(Line2D([0], [0], color=CONSTRAINED_LOYO_COLOR, alpha=0.25, linewidth=8,
                                      label="Year(s) where either LOYO pathway extrapolated beyond its fold's fitted range"))
    fig.legend(handles=legend_handles, loc="lower center", bbox_to_anchor=(0.5, -0.06),
               ncol=2, frameon=False, fontsize=9, labelcolor=m.INK_PRIMARY)

    fig.subplots_adjust(top=0.82, bottom=0.30, hspace=0.6)
    fig.suptitle(
        f"Cumulative WWV Tendency: Amplitude-Constrained vs. Original Modulated Reconstruction — {pretty_region}"
        f"{' (tropical SST projection only)' if domain == 'tropical' else ''}\n"
        "(all curves integrate the slope term only, no intercept; compare in-sample to in-sample and "
        "LOYO to LOYO -- see function docstring)",
        fontsize=11.5, color=m.INK_PRIMARY, fontweight="bold", y=1.0 + 0.16,
    )

    output_dir.mkdir(parents=True, exist_ok=True)
    out_path = output_dir / m.abbreviate_filename(
        f"ersst_cumulative_modulation_constrained_vs_original{'_tropical' if domain == 'tropical' else ''}_"
        f"{region_code.lower().replace('-', '_')}.png"
    )
    fig.savefig(out_path, facecolor=fig.get_facecolor(), bbox_inches="tight")
    if SHOW_PLOTS:
        plt.show()
    plt.close(fig)
    return out_path


# --------------------------------------------------------------------------
# Plotting: variance fit diagnostic (how well do the intercept/linear/
# quadratic terms track the actual squared-predictor values?)
# --------------------------------------------------------------------------


def plot_region_variance_fit_diagnostic(
    patterns_by_month: dict[int, dict],
    region_code: str,
    threshold: int,
    ddt_col: str,
    epoch: pd.Timestamp,
    output_dir: Path,
) -> Path:
    """One figure per region x threshold: a 4-column x 3-row small
    multiple (same grid convention as the main script's own
    plot_region_regression_by_month()) of the up to 12 calendar months'
    VARIANCE fits -- for each month, a scatter of the actual squared-
    predictor samples (predictor_i^2, after the same mean-centering
    modulation_regression_map_by_month() itself uses -- its own
    "variance_samples", plotted against its own "variance_t_months") with
    the fitted long-term curve superimposed, so the intercept/linear/
    quadratic (or higher, if VARIANCE_FIT_DEGREE was raised -- see the
    module docstring's VARIANCE FIT POLYNOMIAL DEGREE section) terms' fit
    quality can be checked BY EYE rather than taken on faith. Degree-
    agnostic: both curves' design matrices are sized from len(log_var_
    coeffs) directly, so this works unchanged whatever degree the patterns
    were actually fit with. Requires `patterns_by_month` to have been
    computed with modulation_regression_map_by_month(..., store_variance_
    debug=True) -- raises KeyError immediately, naming the missing key, if
    it wasn't (a clear signal to fix the call site rather than a silent
    empty plot).

    Two curves are drawn per panel, both evaluated on a fine 200-point
    grid spanning that month's own fitted [t_min, t_max] (no
    extrapolation drawn):
      - the BIAS-CORRECTED fit actually used everywhere else in this
        script (solid, bolder): exp(design_t @ log_var_coeffs) *
        log_var_smear.
      - the NAIVE, uncorrected fit (thin dashed, for contrast only):
        exp(design_t @ log_var_coeffs) alone, i.e. what the curve would
        look like WITHOUT Duan's smearing correction (see
        _fit_log_quadratic_in_time_1d()'s own docstring for why this
        underestimates the true mean by roughly a factor of 3-4 for a
        chi-square(1)-shaped quantity like this one) -- included here so
        the correction's effect is visible directly against the real
        data, not just asserted.

    Each panel's title also reports the log-space R² (1 - SS_res/SS_tot
    of ln(variance_samples) against the fitted log-quadratic, the space
    the fit is actually performed in -- NOT a linear-space R², which
    would be dominated by a handful of the largest, noisiest points in
    this right-skewed, chi-square-shaped quantity) and the window's own
    sample count, so "how well is this fitting" has a number attached,
    not just a visual impression.
    """
    months = sorted(patterns_by_month.keys())
    for month in months:
        for key in ("variance_t_months", "variance_samples", "log_var_coeffs", "log_var_smear"):
            if key not in patterns_by_month[month]:
                raise KeyError(
                    f"patterns_by_month[{month}] has no {key!r} -- call "
                    "modulation_regression_map_by_month(..., store_variance_debug=True) "
                    "before plot_region_variance_fit_diagnostic()."
                )
    pretty_region = m._prettify_region(region_code)

    ncols = 4
    nrows = (len(months) + ncols - 1) // ncols
    fig, axes = plt.subplots(nrows, ncols, figsize=(4.6 * ncols, 3.4 * nrows), dpi=150, squeeze=False)
    axes_flat = axes.flatten()
    fig.patch.set_facecolor(m.CHART_SURFACE)

    month_names = ["Jan", "Feb", "Mar", "Apr", "May", "Jun", "Jul", "Aug", "Sep", "Oct", "Nov", "Dec"]

    for idx, month in enumerate(months):
        row, col = divmod(idx, ncols)
        ax = axes_flat[idx]
        ax.set_facecolor(m.CHART_SURFACE)
        p = patterns_by_month[month]
        t_samples = p["variance_t_months"]
        v_samples = p["variance_samples"]
        log_var_coeffs = p["log_var_coeffs"]
        log_var_smear = p["log_var_smear"]

        ax.grid(True, which="major", axis="both", color=m.GRIDLINE, linewidth=0.8, zorder=0)
        ax.set_axisbelow(True)
        for spine in ax.spines.values():
            spine.set_color(m.AXIS_LINE)
        ax.spines["top"].set_visible(False)
        ax.spines["right"].set_visible(False)
        ax.tick_params(axis="both", which="major", colors=m.INK_SECONDARY, labelsize=7.5)

        ax.scatter(t_samples, v_samples, s=10, color=m.INK_SECONDARY, alpha=0.45,
                   linewidths=0, zorder=2, label="squared predictor (sample)")

        r2_log = float("nan")
        if np.any(np.isnan(log_var_coeffs)) or not np.isfinite(log_var_smear):
            ax.text(0.5, 0.5, "fit failed", transform=ax.transAxes, ha="center", va="center",
                    fontsize=9, color=m.INK_SECONDARY)
        else:
            t_grid = np.linspace(float(t_samples.min()), float(t_samples.max()), 200)
            design_grid = _poly_design_1d(t_grid, len(log_var_coeffs))
            with np.errstate(over="ignore"):
                naive_curve = np.exp(design_grid @ log_var_coeffs)
                corrected_curve = naive_curve * log_var_smear
            ax.plot(t_grid, naive_curve, color=STATIC_SST_TREND_RETAINED_COLOR, linewidth=1.1,
                    linestyle=(0, (1, 1.3)), zorder=3, label="naive (uncorrected) exp(fit)")
            ax.plot(t_grid, corrected_curve, color=MODULATED_COLOR, linewidth=2.0, zorder=4,
                    label="bias-corrected fit (used everywhere else)")

            floored = np.maximum(v_samples, _LOG_VARIANCE_FLOOR)
            log_v = np.log(floored)
            design_samples = _poly_design_1d(t_samples, len(log_var_coeffs))
            log_pred = design_samples @ log_var_coeffs
            ss_res = float(np.sum((log_v - log_pred) ** 2))
            ss_tot = float(np.sum((log_v - log_v.mean()) ** 2))
            r2_log = 1.0 - ss_res / ss_tot if ss_tot > 0 else float("nan")

        ax.set_title(
            f"{month_names[month - 1]}  (log-space R² = {r2_log * 100:.0f}%, n = {len(t_samples)})"
            if np.isfinite(r2_log) else f"{month_names[month - 1]}  (n = {len(t_samples)})",
            fontsize=9, color=m.INK_PRIMARY, loc="left", pad=5,
        )
        if row == nrows - 1:
            ax.set_xlabel(f"Months since {epoch.date()}", color=m.INK_SECONDARY, fontsize=8)
        if col == 0:
            ax.set_ylabel("Squared predictor (std² units)", color=m.INK_SECONDARY, fontsize=8)

    for idx in range(len(months), len(axes_flat)):
        axes_flat[idx].axis("off")

    legend_handles = [
        Line2D([0], [0], marker="o", color="none", markerfacecolor=m.INK_SECONDARY, markersize=6,
               alpha=0.6, label="Squared predictor (sample)"),
        Line2D([0], [0], color=MODULATED_COLOR, linewidth=2.0, label="Bias-corrected fit (used everywhere else)"),
        Line2D([0], [0], color=STATIC_SST_TREND_RETAINED_COLOR, linewidth=1.1, linestyle=(0, (1, 1.3)),
               label="Naive (uncorrected) exp(fit) -- for contrast only"),
    ]
    fig.legend(handles=legend_handles, loc="lower center", bbox_to_anchor=(0.5, -0.03),
               ncol=3, frameon=False, fontsize=9, labelcolor=m.INK_PRIMARY)

    # Name the fit's actual degree in the title rather than hard-coding
    # "Log-Quadratic" -- VARIANCE_FIT_DEGREE may have been raised (e.g. to
    # try a cubic; see the module docstring's VARIANCE FIT POLYNOMIAL
    # DEGREE section). Falls back to the first month with a usable fit;
    # if every month's fit failed, names it generically.
    _degree_names = {1: "Log-Linear", 2: "Log-Quadratic", 3: "Log-Cubic"}
    fit_degree = next(
        (len(patterns_by_month[month]["log_var_coeffs"]) - 1 for month in months
         if not np.any(np.isnan(patterns_by_month[month]["log_var_coeffs"]))),
        None,
    )
    fit_name = _degree_names.get(fit_degree, f"Log-Degree-{fit_degree}" if fit_degree is not None else "Log-Polynomial")

    fig.subplots_adjust(top=0.88, bottom=0.14, hspace=0.5, wspace=0.3)
    fig.suptitle(
        f"Variance Fit Diagnostic: Squared Predictor vs. Time, {fit_name} Fit — "
        f"{ddt_col} > {threshold}°C, {pretty_region}\n"
        "(checks how well the fitted polynomial's terms track the actual data -- "
        "see module docstring's VARIANCE FIT DIAGNOSTIC PLOTS / VARIANCE FIT "
        "POLYNOMIAL DEGREE sections)",
        fontsize=11, color=m.INK_PRIMARY, fontweight="bold", y=1.0 + 0.10,
    )

    output_dir.mkdir(parents=True, exist_ok=True)
    out_path = output_dir / m.abbreviate_filename(
        f"ersst_modulation_variance_fit_diagnostic_{region_code.lower().replace('-', '_')}_thr{threshold}.png"
    )
    fig.savefig(out_path, facecolor=fig.get_facecolor(), bbox_inches="tight")
    if SHOW_PLOTS:
        plt.show()
    plt.close(fig)
    return out_path


def plot_region_amplitude_diagnostic(
    patterns_by_month: dict[int, dict],
    region_code: str,
    threshold: int,
    ddt_col: str,
    epoch: pd.Timestamp,
    output_dir: Path,
    area_weights: np.ndarray | None,
) -> Path:
    """THIS FORK'S OWN DIAGNOSTIC (not in the original script) -- the
    empirical question the whole amplitude-constrained reconstruction
    exists to answer: does the raw, independently-per-cell-fit covariance
    pattern's own spatial amplitude s_raw(t) (see _spatial_std_weighted())
    actually track variance(t) over the record, or does it wander
    independently? If the two move together, the constraint changes
    almost nothing (harmless either way); if they diverge, the constraint
    is doing real work, and this plot shows where.

    One figure per region x threshold, same 4-column x 3-row calendar-
    month grid as plot_region_variance_fit_diagnostic(). Each panel plots
    variance(t) and s_raw(t), each normalized to ITS OWN mean over that
    month's fitted [t_min, t_max] (so both are dimensionless and directly
    comparable on one axis -- they're in different physical units
    otherwise: variance(t) is in predictor-std^2, s_raw(t) is in
    degC*predictor-std). Each panel's title reports two numbers: the
    Pearson correlation between variance(t) and s_raw(t) over that
    window (near +1 means they move together in time, regardless of
    relative scale -- the "safe" case) and the coefficient of variation
    (std/mean) of their RATIO s_raw(t)/variance(t) (near 0 means the
    ratio is close to constant, i.e. s_raw(t) is essentially a fixed
    multiple of variance(t) and the constraint barely changes anything;
    larger means the ratio itself wanders, which is exactly the "extra,
    uncontrolled amplitude" degree of freedom the constraint removes).

    Does NOT require store_variance_debug=True -- unlike plot_region_
    variance_fit_diagnostic(), this only needs cov_coeffs/log_var_coeffs/
    log_var_smear/t_min/t_max, present on every call to modulation_
    regression_map_by_month() regardless of that flag.
    """
    months = sorted(patterns_by_month.keys())
    pretty_region = m._prettify_region(region_code)

    ncols = 4
    nrows = (len(months) + ncols - 1) // ncols
    fig, axes = plt.subplots(nrows, ncols, figsize=(4.6 * ncols, 3.4 * nrows), dpi=150, squeeze=False)
    axes_flat = axes.flatten()
    fig.patch.set_facecolor(m.CHART_SURFACE)

    month_names = ["Jan", "Feb", "Mar", "Apr", "May", "Jun", "Jul", "Aug", "Sep", "Oct", "Nov", "Dec"]
    VARIANCE_LINE_COLOR = MODULATED_COLOR
    S_RAW_LINE_COLOR = STATIC_SST_TREND_RETAINED_COLOR

    for idx, month in enumerate(months):
        row, col = divmod(idx, ncols)
        ax = axes_flat[idx]
        ax.set_facecolor(m.CHART_SURFACE)
        p = patterns_by_month[month]
        log_var_coeffs = p["log_var_coeffs"]
        log_var_smear = p["log_var_smear"]
        cov_coeffs = p["cov_coeffs"]

        ax.grid(True, which="major", axis="both", color=m.GRIDLINE, linewidth=0.8, zorder=0)
        ax.set_axisbelow(True)
        for spine in ax.spines.values():
            spine.set_color(m.AXIS_LINE)
        ax.spines["top"].set_visible(False)
        ax.spines["right"].set_visible(False)
        ax.tick_params(axis="both", which="major", colors=m.INK_SECONDARY, labelsize=7.5)

        if np.any(np.isnan(log_var_coeffs)) or not np.isfinite(log_var_smear):
            ax.text(0.5, 0.5, "fit failed", transform=ax.transAxes, ha="center", va="center",
                    fontsize=9, color=m.INK_SECONDARY)
            ax.set_title(f"{month_names[month - 1]}", fontsize=9, color=m.INK_PRIMARY, loc="left", pad=5)
        else:
            t_grid = np.linspace(p["t_min"], p["t_max"], 200)
            design_var = _poly_design_1d(t_grid, len(log_var_coeffs))
            with np.errstate(over="ignore"):
                var_t = np.exp(design_var @ log_var_coeffs) * log_var_smear
            design_cov = _poly_design_1d(t_grid, cov_coeffs.shape[1])
            cov_t = design_cov @ cov_coeffs.T  # (200, n_grid)
            s_raw_t = _spatial_std_weighted(cov_t, area_weights)  # (200,)

            valid = np.isfinite(var_t) & np.isfinite(s_raw_t) & (var_t > 0) & (s_raw_t > 0)
            if valid.sum() < 2:
                ax.text(0.5, 0.5, "insufficient data", transform=ax.transAxes, ha="center", va="center",
                        fontsize=9, color=m.INK_SECONDARY)
                ax.set_title(f"{month_names[month - 1]}", fontsize=9, color=m.INK_PRIMARY, loc="left", pad=5)
            else:
                var_norm = var_t / var_t[valid].mean()
                s_raw_norm = s_raw_t / s_raw_t[valid].mean()
                ratio = s_raw_t[valid] / var_t[valid]
                ratio_cv = float(ratio.std() / ratio.mean()) if ratio.mean() > 0 else float("nan")
                corr = float(np.corrcoef(var_t[valid], s_raw_t[valid])[0, 1]) if valid.sum() > 2 else float("nan")

                ax.plot(t_grid[valid], var_norm[valid], color=VARIANCE_LINE_COLOR, linewidth=2.0,
                        zorder=3, label="variance(t) / mean")
                ax.plot(t_grid[valid], s_raw_norm[valid], color=S_RAW_LINE_COLOR, linewidth=2.0,
                        linestyle=(0, (4, 1.5)), zorder=3, label="raw pattern spatial amplitude s(t) / mean")

                ax.set_title(
                    f"{month_names[month - 1]}  (corr = {corr:+.2f}, ratio CV = {ratio_cv:.2f})",
                    fontsize=9, color=m.INK_PRIMARY, loc="left", pad=5,
                )

        if row == nrows - 1:
            ax.set_xlabel(f"Months since {epoch.date()}", color=m.INK_SECONDARY, fontsize=8)
        if col == 0:
            ax.set_ylabel("Normalized to own mean (unitless)", color=m.INK_SECONDARY, fontsize=8)

    for idx in range(len(months), len(axes_flat)):
        axes_flat[idx].axis("off")

    legend_handles = [
        Line2D([0], [0], color=VARIANCE_LINE_COLOR, linewidth=2.0, label="variance(t) / mean(variance(t))"),
        Line2D([0], [0], color=S_RAW_LINE_COLOR, linewidth=2.0, linestyle=(0, (4, 1.5)),
               label="raw pattern spatial amplitude s(t) / mean(s(t))"),
    ]
    fig.legend(handles=legend_handles, loc="lower center", bbox_to_anchor=(0.5, -0.03),
               ncol=2, frameon=False, fontsize=9, labelcolor=m.INK_PRIMARY)

    fig.subplots_adjust(top=0.88, bottom=0.14, hspace=0.5, wspace=0.3)
    fig.suptitle(
        f"Amplitude Diagnostic: variance(t) vs. Raw Pattern's Own Spatial Amplitude — "
        f"{ddt_col} > {threshold}°C, {pretty_region}\n"
        "(both normalized to their own mean; corr near +1 and ratio CV near 0 mean the raw "
        "pattern's amplitude already tracks variance(t) -- the constraint changes little there; "
        "see module docstring's WHY THIS FORK EXISTS / THE FIX sections)",
        fontsize=10.5, color=m.INK_PRIMARY, fontweight="bold", y=1.0 + 0.10,
    )

    output_dir.mkdir(parents=True, exist_ok=True)
    out_path = output_dir / m.abbreviate_filename(
        f"ersst_modulation_amplitude_diagnostic_{region_code.lower().replace('-', '_')}_thr{threshold}.png"
    )
    fig.savefig(out_path, facecolor=fig.get_facecolor(), bbox_inches="tight")
    if SHOW_PLOTS:
        plt.show()
    plt.close(fig)
    return out_path


# --------------------------------------------------------------------------
# Main
# --------------------------------------------------------------------------


def _report_trend(rows: list, ddt_col: str, method: str, pc_series: pd.Series,
                  original_tendency: pd.Series, fit: dict, domain: str = "global") -> None:
    """Run m.implied_trend_diagnostic() for one PC(t) series, print the
    summary, and append a flat row (for the trend-diagnostic CSV) to
    `rows`. No-op if RUN_TREND_DIAGNOSTIC is False."""
    if not RUN_TREND_DIAGNOSTIC:
        return
    d = m.implied_trend_diagnostic(
        pc_series, original_tendency, fit,
        n_null=TREND_NULL_N, seed=TREND_NULL_SEED, alpha=TREND_ALPHA,
    )
    label = method if domain == "global" else f"{method}, tropical projection"
    print(m.format_implied_trend_diagnostic(f"{ddt_col} [{label}]", d))
    rows.append({"ddt_col": ddt_col, "method": method, "domain": domain,
                 "constraint_power": _ACTIVE_CONSTRAINT_POWER, **d})


def _add_tropical_pathway(pc: pd.Series, original_tendency: pd.Series, ddt_col: str, method: str,
                          col_key: str, cumulative_series_by_col: dict, pc_series_by_col: dict,
                          trend_rows: list) -> tuple[dict | None, pd.Series | None]:
    """Fit, report and store one tropical-projection PC(t) series. `col_key` names the
    pathway in output columns ('modulated', 'modulated_loyo', 'modulated_constrained',
    'modulated_constrained_loyo'). Returns (fit, implied cumulative), or (None, None)
    when fewer than 10 valid months exist."""
    if int(pc.notna().sum()) < 10:
        print(f"    Skipping tropical {method} for {ddt_col}: fewer than 10 valid months.")
        return None, None
    fit = m.regress_timeseries_with_autocorr_pvalue(pc, original_tendency)
    print(f"    -> [tropical projection, {method}] explains {fit['r2'] * 100:.1f}% of the variance in the "
          f"real WWV tendency (r={fit['r']:+.3f}, autocorr-adj p={fit['pvalue_autocorr_adj']:.2e}, n={fit['n']})")
    _, implied = m.build_implied_cumulative(pc, original_tendency, fit)
    cumulative_series_by_col[f"{ddt_col}_implied_cum_{col_key}_tropical"] = implied
    pc_series_by_col[f"{ddt_col}_PC_{col_key}_tropical"] = pc
    _report_trend(trend_rows, ddt_col, method, pc, original_tendency, fit, "tropical")
    return fit, implied


def _main_one_pass():
    m._check_netcdf_backends()

    wwv_diff = m.load_wwv_diff_csv(m.WWV_DIFF_CSV)
    wwv_anomaly = m.load_wwv_anomaly_csv(m.WWV_ANOMALY_CSV)

    by_region: dict[str, dict[int, str]] = {}
    for col in wwv_diff.columns:
        parsed = m._parse_wwv_diff_column(col)
        if parsed is None:
            continue
        threshold, region = parsed
        by_region.setdefault(region, {})[threshold] = col
    if not by_region:
        sys.exit(f"No WWV_<N>C_<region>_m3_ddt columns found in {m.WWV_DIFF_CSV}.")
    print(f"Loaded WWV tendency series for regions: {list(by_region.keys())}")

    m._ensure_ersst_download(m.ERSST_LOCAL_PATH, m.ERSST_URL, force=m.FORCE_REDOWNLOAD)
    print(f"Loading {m.ERSST_LOCAL_PATH}...")
    lon, lat, sst_time, sst = m.load_ersst(m.ERSST_LOCAL_PATH)
    ny, nx = len(lat), len(lon)
    print(f"ERSST grid: {ny} lat x {nx} lon, {len(sst_time)} months "
          f"({sst_time[0].date()} to {sst_time[-1].date()})")
    sst_2d = sst.reshape(len(sst_time), ny * nx)
    epoch = EPOCH  # module constant (1960-01) -- NOT sst_time[0]; see EPOCH's comment
    area_weights = _area_weights(lat, nx)
    tropical_mask = None
    if RUN_TROPICAL_PROJECTION:
        lat_flat = np.repeat(lat, nx)
        tropical_mask = (lat_flat >= TROPICAL_LAT_MIN) & (lat_flat <= TROPICAL_LAT_MAX)
        print(f"Tropical projection mask: {int(tropical_mask.sum())} of {tropical_mask.size} grid cells "
              f"within {TROPICAL_LAT_MIN}° to {TROPICAL_LAT_MAX}° latitude (projection step only)")

    print(f"\nFitting seasonal cycle + linear + quadratic trend over "
          f"{REFERENCE_START} to {REFERENCE_END}, applying across the full record...")
    _, sst_anom_2d = m.fit_seasonal_trend(sst_time, sst_2d, REFERENCE_START, REFERENCE_END)
    sst_anom_2d_projection = m.detrend_linear_quadratic_2d(sst_time, sst_anom_2d)
    print("(sst_anom_2d_projection is used for BOTH step 1's pattern diagnosis and step "
          "2's projection -- see the module docstring's note on why a trend-retained SST "
          "field was tried first and dropped)")

    if not CUMULATIVE_CSV_PATH.exists():
        sys.exit(
            f"{CUMULATIVE_CSV_PATH} not found -- run the main script "
            "(ersst_wwv_regression_detrended_projection.py) first, so this script "
            "has the static-pattern LOYO cumulative curves to compare against."
        )
    static_cumulative = pd.read_csv(CUMULATIVE_CSV_PATH, index_col=0, parse_dates=True)
    print(f"Loaded static-pattern cumulative-reconstruction series from {CUMULATIVE_CSV_PATH}")

    comparison_rows = []
    pattern_corr_rows = []
    fold_diagnostic_rows = []
    cumulative_series_by_col: dict[str, pd.Series] = {}
    pc_series_by_col: dict[str, pd.Series] = {}
    trend_rows: list[dict] = []

    for region_code, thresholds in by_region.items():
        print(f"\n=== {region_code} ===")
        curves_by_threshold: dict[int, dict[str, pd.Series]] = {}
        skill_by_threshold: dict[int, dict] = {}
        extrapolated_years_by_threshold: dict[int, set[int]] = {}
        curves_tropical_by_threshold: dict[int, dict[str, pd.Series]] = {}
        skill_tropical_by_threshold: dict[int, dict] = {}

        for threshold, ddt_col in sorted(thresholds.items()):
            anomaly_col = ddt_col[: -len("_ddt")]
            if anomaly_col not in wwv_anomaly.columns:
                print(f"  Skipping {ddt_col}: no matching {anomaly_col!r} column in wwv_anomaly.csv")
                continue

            original_tendency = wwv_diff[ddt_col].dropna()
            original_tendency.name = ddt_col
            predictor_std = (original_tendency - original_tendency.mean()) / original_tendency.std()

            print(f"  {ddt_col}: fitting modulation regression (real WWV tendency vs. "
                  "detrended SST field, quadratic-in-t covariance/variance, "
                  "area-weighted-global-mean removed)...")
            patterns_by_month = modulation_regression_map_by_month(
                predictor_std, sst_anom_2d_projection, sst_time, epoch,
                area_weights=area_weights, store_variance_debug=True,
                variance_fit_degree=VARIANCE_FIT_DEGREE, cov_fit_degree=COV_FIT_DEGREE,
            )
            if not patterns_by_month:
                print(f"    Skipping {ddt_col}: no calendar month had enough overlapping data.")
                continue

            out_variance_diag = plot_region_variance_fit_diagnostic(
                patterns_by_month, region_code, threshold, ddt_col, epoch, FORK_OUTPUT_DIR,
            )
            print(f"  wrote {out_variance_diag}")

            # --- THIS FORK'S OWN diagnostic (option (2) from the user's
            # directive): does the raw covariance pattern's own spatial
            # amplitude s_raw(t) actually track variance(t), or does it drift
            # independently? See plot_region_amplitude_diagnostic()'s docstring
            # and the module docstring's "DIAGNOSTICS ADDED HERE" section. ---
            out_amplitude_diag = plot_region_amplitude_diagnostic(
                patterns_by_month, region_code, threshold, ddt_col, epoch, FORK_OUTPUT_DIR, area_weights,
            )
            print(f"  wrote {out_amplitude_diag}")

            pc_modulated = project_onto_modulated_monthly_patterns(
                patterns_by_month, sst_anom_2d_projection, sst_time, epoch,
            )
            pc_modulated_series = pd.Series(pc_modulated, index=sst_time, name=f"PC_modulated_{ddt_col}")
            pc_series_by_col[f"{ddt_col}_PC_modulated"] = pc_modulated_series

            fit_modulated = m.regress_timeseries_with_autocorr_pvalue(pc_modulated_series, original_tendency)
            print(f"    -> modulation-regression pattern explains {fit_modulated['r2'] * 100:.1f}% "
                  f"of the variance in the real WWV tendency (r={fit_modulated['r']:+.3f}, "
                  f"p={fit_modulated['pvalue']:.2e}, "
                  f"autocorr-adj p={fit_modulated['pvalue_autocorr_adj']:.2e}, n={fit_modulated['n']}) "
                  "[in-sample]")

            actual_cum, implied_cum_modulated = m.build_implied_cumulative(
                pc_modulated_series, original_tendency, fit_modulated
            )
            cumulative_series_by_col[f"{ddt_col}_actual_cum"] = actual_cum
            cumulative_series_by_col[f"{ddt_col}_implied_cum_modulated"] = implied_cum_modulated
            _report_trend(trend_rows, ddt_col, "in-sample", pc_modulated_series, original_tendency, fit_modulated)
            curves_by_threshold[threshold] = {"actual": actual_cum, "modulated": implied_cum_modulated}
            cum_by_method = {"in_sample": implied_cum_modulated}
            fit_by_method = {"in_sample": fit_modulated}

            # --- Leave-one-year-out cross-validated version (see project_onto_
            # modulated_monthly_patterns_loyo() and the module docstring's LEAVE-
            # ONE-YEAR-OUT CROSS-VALIDATION section) -- cached the same way as the
            # main script's own static-pattern LOYO, since it costs roughly
            # N_YEARS refits, same order of magnitude as that one. ---
            loyo_cache_key = _modulation_loyo_cache_key(
                predictor_std, MONTH_WINDOW_RADIUS, LOYO_BUFFER_YEARS, area_weights,
                variance_fit_degree=VARIANCE_FIT_DEGREE, cov_fit_degree=COV_FIT_DEGREE,
                tropical_mask=tropical_mask,
            )
            loyo_result = None
            if USE_MODULATION_LOYO_CACHE:
                loyo_result = m.load_loyo_cache(
                    region_code, threshold, loyo_cache_key, cache_dir=MODULATION_LOYO_CACHE_DIR,
                )
            if loyo_result is not None:
                print(f"    (loaded cached LOYO modulation-regression result for {ddt_col})")
            else:
                # The actual fold count is the number of years the
                # PREDICTOR covers, not sst_time's own (much longer) range
                # -- see project_onto_modulated_monthly_patterns_loyo()'s
                # fold-year restriction.
                n_years = len(np.unique(predictor_std.dropna().index.year))
                print(f"    fitting LOYO modulation regression ({n_years} folds, "
                      f"buffer_years={LOYO_BUFFER_YEARS}) -- this refits every calendar "
                      "month's quadratic-in-t curves once per held-out year...")
                loyo_result = project_onto_modulated_monthly_patterns_loyo(
                    predictor_std, sst_anom_2d_projection, sst_time, epoch,
                    buffer_years=LOYO_BUFFER_YEARS, area_weights=area_weights,
                    progress_label=f"{ddt_col}", variance_fit_degree=VARIANCE_FIT_DEGREE,
                    cov_fit_degree=COV_FIT_DEGREE, tropical_mask=tropical_mask,
                )
                if USE_MODULATION_LOYO_CACHE:
                    m.save_loyo_cache(
                        region_code, threshold, loyo_cache_key, loyo_result,
                        cache_dir=MODULATION_LOYO_CACHE_DIR,
                    )

            pc_loyo_series = pd.Series(loyo_result["pc_loyo"], index=sst_time, name=f"PC_modulated_loyo_{ddt_col}")
            extrapolation_series = pd.Series(
                loyo_result["extrapolation_months"], index=sst_time, name=f"{ddt_col}_extrapolation_months_loyo",
            )
            n_loyo_valid = int(pc_loyo_series.notna().sum())
            if n_loyo_valid >= 10:
                fit_modulated_loyo = m.regress_timeseries_with_autocorr_pvalue(pc_loyo_series, original_tendency)
                print(f"    -> LOYO modulation-regression pattern explains "
                      f"{fit_modulated_loyo['r2'] * 100:.1f}% of the variance in the real WWV "
                      f"tendency (r={fit_modulated_loyo['r']:+.3f}, p={fit_modulated_loyo['pvalue']:.2e}, "
                      f"autocorr-adj p={fit_modulated_loyo['pvalue_autocorr_adj']:.2e}, "
                      f"n={fit_modulated_loyo['n']}) [LOYO cross-validated]")
                actual_cum_loyo, implied_cum_modulated_loyo = m.build_implied_cumulative(
                    pc_loyo_series, original_tendency, fit_modulated_loyo
                )
                cumulative_series_by_col[f"{ddt_col}_implied_cum_modulated_loyo"] = implied_cum_modulated_loyo
                _report_trend(trend_rows, ddt_col, "LOYO", pc_loyo_series, original_tendency, fit_modulated_loyo)
                curves_by_threshold[threshold]["modulated_loyo"] = implied_cum_modulated_loyo
                cum_by_method["loyo"] = implied_cum_modulated_loyo
                fit_by_method["loyo"] = fit_modulated_loyo
                # Exported ONLY when the LOYO pathway had enough valid
                # out-of-fold months to be usable -- a downstream consumer
                # (e.g. sst_solar_combined_wwv_regression.py) should treat
                # a missing "_PC_modulated_loyo" column as "not enough LOYO
                # coverage for this region/threshold," not a bug.
                pc_series_by_col[f"{ddt_col}_PC_modulated_loyo"] = pc_loyo_series
            else:
                print(f"    Skipping LOYO comparison for {ddt_col}: fewer than 10 valid "
                      f"out-of-fold months ({n_loyo_valid}).")
                fit_by_method["loyo"] = None
            cumulative_series_by_col[f"{ddt_col}_extrapolation_months_loyo"] = extrapolation_series
            skill_by_threshold[threshold] = fit_by_method

            # --- Extrapolation diagnostic: which calendar years' LOYO evaluation
            # fell outside their own fold's fitted t-range (see project_onto_
            # modulated_monthly_patterns_loyo()'s EXTRAPOLATION DIAGNOSTIC). ---
            years_extrapolated = set(
                int(y) for y in sst_time.year[loyo_result["extrapolation_months"] > 0]
            )
            extrapolated_years_by_threshold[threshold] = years_extrapolated
            if years_extrapolated:
                print(f"    -> LOYO extrapolation: {len(years_extrapolated)} year(s) evaluated "
                      "beyond their own fold's fitted t-range "
                      f"({min(years_extrapolated)}-{max(years_extrapolated)} span) -- "
                      "expected to concentrate near the record's edges (see module docstring)")
            for year, (fold_t_min, fold_t_max) in sorted(loyo_result["fold_t_range_by_year"].items()):
                rows_year = sst_time.year == year
                max_ext = float(np.nanmax(loyo_result["extrapolation_months"][rows_year])) if np.any(rows_year) else np.nan
                fold_diagnostic_rows.append({
                    "region": region_code, "threshold_C": threshold, "year": year,
                    "fold_t_min_months": fold_t_min, "fold_t_max_months": fold_t_max,
                    "fold_t_range_width_months": fold_t_max - fold_t_min,
                    "max_extrapolation_months": max_ext,
                    "extrapolated": bool(max_ext > 0) if np.isfinite(max_ext) else False,
                })

            # --- THIS FORK'S OWN ADDITION (option (3) from the user's directive):
            # the amplitude-constrained pathway, evaluated through the SAME
            # patterns_by_month fit above -- only how the pattern is EVALUATED
            # differs (see _apply_amplitude_constraint() and the module
            # docstring's "THE FIX: AMPLITUDE-CONSTRAINED RECONSTRUCTION"
            # section), both in-sample and LOYO. This is the direct empirical
            # test of whether the "cooling" episodes seen in the original
            # modulated reconstruction survive once the pattern's amplitude is
            # tied to variance(t) instead of floating independently -- the
            # user's stated top priority ("Finding a way to independently
            # verify the signal would be more important than other questions
            # right now"). The LOYO fold refits themselves (modulation_
            # regression_map_by_month() per excluded year) are UNCHANGED by
            # amplitude_constrained -- only the projection step differs -- so
            # the fold_t_range_by_year/extrapolation_months diagnostics above
            # apply equally to this pathway's LOYO curve; nothing new needed
            # there. ---
            pc_constrained = project_onto_modulated_monthly_patterns(
                patterns_by_month, sst_anom_2d_projection, sst_time, epoch,
                amplitude_constrained=True, area_weights=area_weights,
                constraint_power=_ACTIVE_CONSTRAINT_POWER,
            )
            pc_constrained_series = pd.Series(
                pc_constrained, index=sst_time, name=f"PC_modulated_constrained_{ddt_col}"
            )
            pc_series_by_col[f"{ddt_col}_PC_modulated_constrained"] = pc_constrained_series

            fit_constrained = m.regress_timeseries_with_autocorr_pvalue(pc_constrained_series, original_tendency)
            print(f"    -> amplitude-constrained pattern explains {fit_constrained['r2'] * 100:.1f}% "
                  f"of the variance in the real WWV tendency (r={fit_constrained['r']:+.3f}, "
                  f"p={fit_constrained['pvalue']:.2e}, "
                  f"autocorr-adj p={fit_constrained['pvalue_autocorr_adj']:.2e}, n={fit_constrained['n']}) "
                  f"[in-sample, amplitude-constrained, power {_ACTIVE_CONSTRAINT_POWER}]")

            _, implied_cum_constrained = m.build_implied_cumulative(
                pc_constrained_series, original_tendency, fit_constrained
            )
            cumulative_series_by_col[f"{ddt_col}_implied_cum_modulated_constrained"] = implied_cum_constrained
            _report_trend(trend_rows, ddt_col, f"in-sample, amplitude-constrained (power {_ACTIVE_CONSTRAINT_POWER})", pc_constrained_series, original_tendency, fit_constrained)
            curves_by_threshold[threshold]["modulated_constrained"] = implied_cum_constrained
            skill_by_threshold[threshold]["in_sample_constrained"] = fit_constrained

            loyo_cache_key_constrained = _modulation_loyo_cache_key(
                predictor_std, MONTH_WINDOW_RADIUS, LOYO_BUFFER_YEARS, area_weights,
                variance_fit_degree=VARIANCE_FIT_DEGREE, cov_fit_degree=COV_FIT_DEGREE,
                amplitude_constrained=True, constraint_powers=_constraint_powers(),
                tropical_mask=tropical_mask,
            )
            loyo_result_constrained = None
            if USE_MODULATION_LOYO_CACHE:
                loyo_result_constrained = m.load_loyo_cache(
                    region_code, threshold, loyo_cache_key_constrained, cache_dir=MODULATION_LOYO_CACHE_DIR,
                )
            if loyo_result_constrained is not None:
                print(f"    (loaded cached LOYO amplitude-constrained result for {ddt_col})")
            else:
                # See the original pathway's own fold-count comment above --
                # the actual fold count is the predictor's own year coverage,
                # not sst_time's.
                n_years_constrained = len(np.unique(predictor_std.dropna().index.year))
                print(f"    fitting LOYO amplitude-constrained modulation regression "
                      f"({n_years_constrained} folds, buffer_years={LOYO_BUFFER_YEARS}) -- "
                      "note: this refits the same per-fold curves the original pathway's LOYO just "
                      "fit above; only the projection step differs, but the refits aren't shared "
                      "between the two calls, so this doubles the LOYO cost (cached separately "
                      "under MODULATION_LOYO_CACHE_DIR, same as the original pathway)...")
                loyo_result_constrained = project_onto_modulated_monthly_patterns_loyo(
                    predictor_std, sst_anom_2d_projection, sst_time, epoch,
                    buffer_years=LOYO_BUFFER_YEARS, area_weights=area_weights,
                    progress_label=f"{ddt_col} [constrained]", variance_fit_degree=VARIANCE_FIT_DEGREE,
                    cov_fit_degree=COV_FIT_DEGREE, amplitude_constrained=True,
                    constraint_powers=_constraint_powers(), tropical_mask=tropical_mask,
                )
                if USE_MODULATION_LOYO_CACHE:
                    m.save_loyo_cache(
                        region_code, threshold, loyo_cache_key_constrained, loyo_result_constrained,
                        cache_dir=MODULATION_LOYO_CACHE_DIR,
                    )

            pc_constrained_loyo_series = pd.Series(
                loyo_result_constrained["pc_loyo_by_power"][_ACTIVE_CONSTRAINT_POWER], index=sst_time,
                name=f"PC_modulated_constrained_loyo_{ddt_col}",
            )
            n_loyo_valid_constrained = int(pc_constrained_loyo_series.notna().sum())
            if n_loyo_valid_constrained >= 10:
                fit_constrained_loyo = m.regress_timeseries_with_autocorr_pvalue(
                    pc_constrained_loyo_series, original_tendency
                )
                print(f"    -> LOYO amplitude-constrained pattern explains "
                      f"{fit_constrained_loyo['r2'] * 100:.1f}% of the variance in the real WWV "
                      f"tendency (r={fit_constrained_loyo['r']:+.3f}, p={fit_constrained_loyo['pvalue']:.2e}, "
                      f"autocorr-adj p={fit_constrained_loyo['pvalue_autocorr_adj']:.2e}, "
                      f"n={fit_constrained_loyo['n']}) [LOYO cross-validated, amplitude-constrained, power {_ACTIVE_CONSTRAINT_POWER}]")
                _, implied_cum_constrained_loyo = m.build_implied_cumulative(
                    pc_constrained_loyo_series, original_tendency, fit_constrained_loyo
                )
                cumulative_series_by_col[
                    f"{ddt_col}_implied_cum_modulated_constrained_loyo"
                ] = implied_cum_constrained_loyo
                _report_trend(trend_rows, ddt_col, f"LOYO, amplitude-constrained (power {_ACTIVE_CONSTRAINT_POWER})", pc_constrained_loyo_series, original_tendency, fit_constrained_loyo)
                curves_by_threshold[threshold]["modulated_constrained_loyo"] = implied_cum_constrained_loyo
                skill_by_threshold[threshold]["loyo_constrained"] = fit_constrained_loyo
                pc_series_by_col[f"{ddt_col}_PC_modulated_constrained_loyo"] = pc_constrained_loyo_series
            else:
                print(f"    Skipping LOYO amplitude-constrained comparison for {ddt_col}: fewer than "
                      f"10 valid out-of-fold months ({n_loyo_valid_constrained}).")
                skill_by_threshold[threshold]["loyo_constrained"] = None

            # --- Tropical-only projection of the SAME fitted patterns, for both pathways, in-sample
            # and LOYO (see the module docstring's TROPICAL-ONLY PROJECTION section). The WWV series
            # reproduced is unchanged (e.g. the full-band volume); only the SST entering N and D is
            # restricted. The amplitude constraint stays global. ---
            if tropical_mask is not None:
                trop_curves = {"actual": actual_cum}
                trop_fits: dict = {"in_sample": None, "loyo": None,
                                   "in_sample_constrained": None, "loyo_constrained": None}
                pc_t = pd.Series(
                    project_onto_modulated_monthly_patterns(
                        patterns_by_month, sst_anom_2d_projection, sst_time, epoch, restrict_mask=tropical_mask,
                    ), index=sst_time, name=f"PC_modulated_tropical_{ddt_col}",
                )
                fit_t, imp_t = _add_tropical_pathway(
                    pc_t, original_tendency, ddt_col, "in-sample", "modulated",
                    cumulative_series_by_col, pc_series_by_col, trend_rows)
                if imp_t is not None:
                    trop_curves["modulated"], trop_fits["in_sample"] = imp_t, fit_t
                if "pc_loyo_tropical" in loyo_result:
                    pc_t = pd.Series(loyo_result["pc_loyo_tropical"], index=sst_time,
                                     name=f"PC_modulated_loyo_tropical_{ddt_col}")
                    fit_t, imp_t = _add_tropical_pathway(
                        pc_t, original_tendency, ddt_col, "LOYO", "modulated_loyo",
                        cumulative_series_by_col, pc_series_by_col, trend_rows)
                    if imp_t is not None:
                        trop_curves["modulated_loyo"], trop_fits["loyo"] = imp_t, fit_t
                pc_t = pd.Series(
                    project_onto_modulated_monthly_patterns(
                        patterns_by_month, sst_anom_2d_projection, sst_time, epoch,
                        amplitude_constrained=True, area_weights=area_weights,
                        constraint_power=_ACTIVE_CONSTRAINT_POWER, restrict_mask=tropical_mask,
                    ), index=sst_time, name=f"PC_modulated_constrained_tropical_{ddt_col}",
                )
                fit_t, imp_t = _add_tropical_pathway(
                    pc_t, original_tendency, ddt_col,
                    f"in-sample, amplitude-constrained (power {_ACTIVE_CONSTRAINT_POWER})",
                    "modulated_constrained", cumulative_series_by_col, pc_series_by_col, trend_rows)
                if imp_t is not None:
                    trop_curves["modulated_constrained"], trop_fits["in_sample_constrained"] = imp_t, fit_t
                if "pc_loyo_tropical_by_power" in loyo_result_constrained:
                    pc_t = pd.Series(
                        loyo_result_constrained["pc_loyo_tropical_by_power"][_ACTIVE_CONSTRAINT_POWER],
                        index=sst_time, name=f"PC_modulated_constrained_loyo_tropical_{ddt_col}",
                    )
                    fit_t, imp_t = _add_tropical_pathway(
                        pc_t, original_tendency, ddt_col,
                        f"LOYO, amplitude-constrained (power {_ACTIVE_CONSTRAINT_POWER})",
                        "modulated_constrained_loyo", cumulative_series_by_col, pc_series_by_col, trend_rows)
                    if imp_t is not None:
                        trop_curves["modulated_constrained_loyo"], trop_fits["loyo_constrained"] = imp_t, fit_t
                for k in ("modulated_loyo", "modulated_constrained_loyo"):
                    if k in curves_by_threshold[threshold]:
                        trop_curves[f"{k}_global"] = curves_by_threshold[threshold][k]
                curves_tropical_by_threshold[threshold] = trop_curves
                skill_tropical_by_threshold[threshold] = trop_fits

            # --- Direct original-vs-constrained comparison -- the core empirical
            # question this fork exists to answer (see module docstring's "WHY
            # THIS FORK EXISTS"): how much does constraining the pattern's
            # amplitude to track variance(t) change the implied cumulative curve,
            # for in-sample and (the fairer, apples-to-apples one) LOYO? ---
            comparisons_to_run = [("in_sample", implied_cum_modulated, implied_cum_constrained)]
            if ("modulated_loyo" in curves_by_threshold[threshold]
                    and "modulated_constrained_loyo" in curves_by_threshold[threshold]):
                comparisons_to_run.append(("loyo", implied_cum_modulated_loyo, implied_cum_constrained_loyo))
            for method, orig_cum, constrained_cum in comparisons_to_run:
                common_idx = orig_cum.index.intersection(constrained_cum.index)
                if len(common_idx) >= 10:
                    diff = constrained_cum.reindex(common_idx) - orig_cum.reindex(common_idx)
                    rms_diff = float(np.sqrt(np.mean(diff.to_numpy() ** 2)))
                    max_diff = float(np.max(np.abs(diff.to_numpy())))
                    corr = float(np.corrcoef(
                        orig_cum.reindex(common_idx).to_numpy(), constrained_cum.reindex(common_idx).to_numpy()
                    )[0, 1])
                else:
                    rms_diff = max_diff = corr = float("nan")
                print(f"    -> constrained vs. original [{method}]: RMS difference {rms_diff:.2f} km³, "
                      f"max |difference| {max_diff:.2f} km³, correlation {corr:+.3f} "
                      f"(over {len(common_idx)} common months)")
                comparison_rows.append({
                    "region": region_code, "threshold_C": threshold,
                    "comparison": f"modulated_constrained_vs_modulated_{method}", "modulated_method": method,
                    "rms_diff_km3": rms_diff, "max_abs_diff_km3": max_diff,
                    "corr_constrained_vs_original": corr, "n_common_months": len(common_idx),
                })

            # --- Compare against the static-pattern LOYO cumulative curves already
            # written by the main script (both integrate the slope term only, no
            # intercept -- see build_implied_cumulative()'s WHY THE INTERCEPT IS
            # EXCLUDED note, unchanged here). Both the in-sample AND the LOYO
            # modulated reconstruction are compared -- the LOYO one is the fair,
            # apples-to-apples comparison against these two (also LOYO) static
            # curves; the in-sample one is kept for reference (see the module
            # docstring's and plot_region_modulated_vs_static_cumulative()'s own
            # NOTE ON FAIRNESS). ---
            for method, implied_cum in cum_by_method.items():
                fit_this_method = fit_by_method[method]
                for label, col_suffix in (
                    ("trend_retained", "_implied_cum_trend_pattern_loyocv"),
                    ("sst_trend_retained", "_implied_cum_sst_trend_pattern_loyocv"),
                ):
                    col_name = f"{ddt_col}{col_suffix}"
                    if col_name not in static_cumulative.columns:
                        if method == "in_sample":  # only warn once per static column, not per method
                            print(f"    Note: {col_name!r} not found in {CUMULATIVE_CSV_PATH.name} -- "
                                  "skipping that comparison (re-run the main script to regenerate it).")
                        continue
                    static_series = static_cumulative[col_name].dropna()
                    static_series.name = col_name
                    if method == "in_sample":
                        curves_by_threshold[threshold][label] = static_series

                    common_idx = implied_cum.index.intersection(static_series.index)
                    if len(common_idx) >= 10:
                        diff = implied_cum.reindex(common_idx) - static_series.reindex(common_idx)
                        rms_diff = float(np.sqrt(np.mean(diff.to_numpy() ** 2)))
                        max_diff = float(np.max(np.abs(diff.to_numpy())))
                    else:
                        rms_diff = max_diff = float("nan")
                    print(f"    -> modulated [{method}] vs. static {label}: RMS difference "
                          f"{rms_diff:.2f} km³, max |difference| {max_diff:.2f} km³ "
                          f"(over {len(common_idx)} common months)")
                    comparison_rows.append({
                        "region": region_code, "threshold_C": threshold,
                        "comparison": f"modulated_{method}_vs_{label}", "modulated_method": method,
                        "r2_modulated": fit_this_method["r2"], "r_modulated": fit_this_method["r"],
                        "pvalue_modulated": fit_this_method["pvalue"],
                        "pvalue_autocorr_adj_modulated": fit_this_method["pvalue_autocorr_adj"],
                        "n_modulated": fit_this_method["n"],
                        "rms_diff_km3": rms_diff, "max_abs_diff_km3": max_diff,
                        "n_common_months": len(common_idx),
                    })

            # --- Pattern-itself comparison: evaluate the modulated pattern at the
            # earliest and latest times EVERY calendar month's own fit covers (no
            # extrapolation for any month -- see the max/min bound choice below),
            # and correlate the two spatial maps per month -- a direct answer to
            # "how much has the pattern itself changed." ---
            t_early = max(p["t_min"] for p in patterns_by_month.values())
            t_late = min(p["t_max"] for p in patterns_by_month.values())
            slope_early_by_month = modulated_slope_at_time(patterns_by_month, t_early)
            slope_late_by_month = modulated_slope_at_time(patterns_by_month, t_late)

            this_threshold_corrs = []
            for month in sorted(set(slope_early_by_month) & set(slope_late_by_month)):
                early = slope_early_by_month[month]
                late = slope_late_by_month[month]
                valid = ~np.isnan(early) & ~np.isnan(late)
                if valid.sum() < 10:
                    continue
                corr = float(np.corrcoef(early[valid], late[valid])[0, 1])
                this_threshold_corrs.append(corr)
                pattern_corr_rows.append({
                    "region": region_code, "threshold_C": threshold, "month": month,
                    "t_early_months": t_early, "t_late_months": t_late, "spatial_corr": corr,
                })
            if this_threshold_corrs:
                print(f"    -> pattern-itself change: median early-vs-late (t={t_early:.0f} vs. "
                      f"t={t_late:.0f} months since {epoch.date()}) spatial correlation across "
                      f"calendar months = {float(np.median(this_threshold_corrs)):+.3f} "
                      "(1.0 = pattern unchanged)")

            # --- Early/late pattern-map figures (reusing plot_region_regression_
            # by_month() unchanged, with an all-NaN pvalue array -- see the module
            # docstring's WHAT THIS IS NOT). ---
            if slope_early_by_month and slope_late_by_month:
                slope_2d_early = {mo: s.reshape(ny, nx) for mo, s in slope_early_by_month.items()}
                slope_2d_late = {mo: s.reshape(ny, nx) for mo, s in slope_late_by_month.items()}
                nan_pvalue_early = {mo: np.full((ny, nx), np.nan) for mo in slope_2d_early}
                nan_pvalue_late = {mo: np.full((ny, nx), np.nan) for mo in slope_2d_late}

                vmax = max(1e-6, np.nanpercentile(
                    np.abs(np.concatenate(
                        [s.ravel() for s in slope_2d_early.values()]
                        + [s.ravel() for s in slope_2d_late.values()]
                    )), 99
                ))
                out_early = m.plot_region_regression_by_month(
                    lon, lat, slope_2d_early, nan_pvalue_early, region_code, threshold,
                    FORK_OUTPUT_DIR, vmax,
                    predictand_qualifier=f"Real (undetrended), modulated pattern at t={t_early:.0f}mo",
                    filename_suffix="_modulation_early",
                )
                out_late = m.plot_region_regression_by_month(
                    lon, lat, slope_2d_late, nan_pvalue_late, region_code, threshold,
                    FORK_OUTPUT_DIR, vmax,
                    predictand_qualifier=f"Real (undetrended), modulated pattern at t={t_late:.0f}mo",
                    filename_suffix="_modulation_late",
                )
                print(f"  wrote {out_early}")
                print(f"  wrote {out_late}")

            # --- AMPLITUDE-CONSTRAINED early/late pattern maps: the patterns
            # this pathway's PC_modulated_constrained(t) is actually projected
            # onto (raw covariance shape rescaled so its spatial amplitude
            # follows variance(t)**power -- see _apply_amplitude_constraint()).
            # The maps above (..._modulation_early/late) are the ORIGINAL,
            # unconstrained cov(t)/var(t) patterns and are kept unchanged so the
            # two can be compared; these get their own file names
            # (..._modulation_constrained_early/late) so nothing is overwritten.
            # Same layouts as every by-month map (m.MAP_LAYOUTS: 4-season
            # publication figure and/or the 12-month grid). ---
            if PLOT_CONSTRAINED_PATTERN_MAPS and patterns_by_month:
                c_early = modulated_slope_at_time(
                    patterns_by_month, t_early, amplitude_constrained=True,
                    area_weights=area_weights, constraint_power=_ACTIVE_CONSTRAINT_POWER)
                c_late = modulated_slope_at_time(
                    patterns_by_month, t_late, amplitude_constrained=True,
                    area_weights=area_weights, constraint_power=_ACTIVE_CONSTRAINT_POWER)
                if c_early and c_late:
                    c2d_early = {mo: s_.reshape(ny, nx) for mo, s_ in c_early.items()}
                    c2d_late = {mo: s_.reshape(ny, nx) for mo, s_ in c_late.items()}
                    c_vmax = max(1e-6, np.nanpercentile(
                        np.abs(np.concatenate(
                            [s_.ravel() for s_ in c2d_early.values()]
                            + [s_.ravel() for s_ in c2d_late.values()]
                        )), 99
                    ))
                    for tag_, c2d, t_ in (("early", c2d_early, t_early), ("late", c2d_late, t_late)):
                        out_c = m.plot_region_regression_by_month(
                            lon, lat, c2d, {mo: np.full((ny, nx), np.nan) for mo in c2d},
                            region_code, threshold, FORK_OUTPUT_DIR, c_vmax,
                            predictand_qualifier=(f"Real (undetrended), amplitude-constrained (power "
                                                  f"{_ACTIVE_CONSTRAINT_POWER}) modulated pattern at t={t_:.0f}mo"),
                            filename_suffix=f"_modulation_constrained_{tag_}",
                        )
                        print(f"  wrote {out_c}")

        # One multi-panel (one panel per threshold) cumulative-comparison figure
        # per region -- accumulated across the threshold loop above, then plotted
        # once here, so each threshold gets its own panel instead of each
        # threshold's call overwriting the same file (same reason every other
        # script in this pipeline accumulates before plotting).
        if curves_by_threshold:
            out_cum = plot_region_modulated_vs_static_cumulative(
                curves_by_threshold, skill_by_threshold, region_code, FORK_OUTPUT_DIR,
                extrapolated_years_by_threshold=extrapolated_years_by_threshold,
            )
            print(f"  wrote {out_cum}")

            # --- THIS FORK'S OWN figure: the direct original-vs-amplitude-
            # constrained comparison (the empirical answer to "is the cooling
            # real" -- see plot_region_constrained_vs_original_cumulative()'s
            # docstring). ---
            out_cum_constrained = plot_region_constrained_vs_original_cumulative(
                curves_by_threshold, skill_by_threshold, region_code, FORK_OUTPUT_DIR,
                extrapolated_years_by_threshold=extrapolated_years_by_threshold,
            )
            print(f"  wrote {out_cum_constrained}")
        if curves_tropical_by_threshold:
            out_cum_constrained_trop = plot_region_constrained_vs_original_cumulative(
                curves_tropical_by_threshold, skill_tropical_by_threshold, region_code, FORK_OUTPUT_DIR,
                extrapolated_years_by_threshold=extrapolated_years_by_threshold, domain="tropical",
            )
            print(f"  wrote {out_cum_constrained_trop}")

    # Everything below writes under FORK_OUTPUT_DIR (defensively created here
    # too, in case no plot above happened to run first and create it).
    FORK_OUTPUT_DIR.mkdir(parents=True, exist_ok=True)

    if comparison_rows:
        summary_path = FORK_OUTPUT_DIR / m.abbreviate_filename("ersst_modulation_regression_summary.csv")
        pd.DataFrame(comparison_rows).to_csv(summary_path, index=False)
        print(f"\nWrote modulated-vs-static AND constrained-vs-original comparison summary "
              f"(see the 'comparison' column) to {summary_path}")

    if pattern_corr_rows:
        corr_path = FORK_OUTPUT_DIR / m.abbreviate_filename("ersst_modulation_pattern_correlation.csv")
        pd.DataFrame(pattern_corr_rows).to_csv(corr_path, index=False)
        print(f"Wrote early-vs-late pattern-correlation summary to {corr_path}")

    if fold_diagnostic_rows:
        fold_diag_path = FORK_OUTPUT_DIR / m.abbreviate_filename("ersst_modulation_loyo_fold_diagnostics.csv")
        pd.DataFrame(fold_diagnostic_rows).to_csv(fold_diag_path, index=False)
        print(f"Wrote per-year LOYO fold diagnostics (fitted t-range, extrapolation) to {fold_diag_path}")

    if cumulative_series_by_col:
        cumulative_csv_path = FORK_OUTPUT_DIR / m.abbreviate_filename(
            "ersst_modulation_cumulative_reconstruction.csv"
        )
        pd.DataFrame(cumulative_series_by_col).to_csv(cumulative_csv_path)
        print(f"Wrote modulated actual-vs-implied cumulative series (original AND "
              f"amplitude-constrained columns) to {cumulative_csv_path}")

    if trend_rows:
        trend_csv_path = FORK_OUTPUT_DIR / TREND_CSV_NAME
        pd.DataFrame(trend_rows).to_csv(trend_csv_path, index=False)
        print(f"Wrote long-term-trend diagnostic (implied vs. actual trend, null p-value, verdict) "
              f"to {trend_csv_path}")

    if pc_series_by_col:
        pc_series_path = FORK_OUTPUT_DIR / MODULATION_PC_SERIES_CSV_NAME
        pd.DataFrame(pc_series_by_col).to_csv(pc_series_path)
        print(f"Wrote raw (non-cumulative) modulated PC(t) projection series to {pc_series_path} "
              "(columns: '<ddt_col>_PC_modulated' [in-sample, original] and, where enough LOYO "
              "coverage existed, '<ddt_col>_PC_modulated_loyo' [LOYO, original]; plus the "
              "amplitude-constrained counterparts, '<ddt_col>_PC_modulated_constrained' and "
              "'<ddt_col>_PC_modulated_constrained_loyo') -- for use as a predictor in downstream "
              "scripts (e.g. sst_solar_combined_wwv_regression.py) without redoing this script's "
              "own SST pattern diagnosis.")


def main():
    """Run the full pipeline once per requested AMPLITUDE_CONSTRAINT_POWER
    (see that setting's comment), each pass writing to its own subfolder
    FORK_OUTPUT_DIR / "power<N>" so nothing collides. The original-pathway
    LOYO and the constrained LOYO (which covers ALL requested powers in a
    single fold refit) are cached, so later passes reload rather than
    refit; only the cheap in-sample steps and the figures are redone."""
    global FORK_OUTPUT_DIR, _ACTIVE_CONSTRAINT_POWER
    powers = _constraint_powers()
    base_dir = FORK_OUTPUT_DIR
    original_active = _ACTIVE_CONSTRAINT_POWER
    try:
        for p in powers:
            _ACTIVE_CONSTRAINT_POWER = p
            FORK_OUTPUT_DIR = base_dir / f"power{p}"
            print("\n" + "=" * 78)
            print(f"AMPLITUDE CONSTRAINT POWER = {p}  "
                  f"(cov_constrained = raw_shape * variance(t)^{p}; outputs -> {FORK_OUTPUT_DIR})")
            print("=" * 78)
            _main_one_pass()
    finally:
        FORK_OUTPUT_DIR = base_dir
        _ACTIVE_CONSTRAINT_POWER = original_active


if __name__ == "__main__":
    main()
