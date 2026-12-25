# P210 — microglial carrier–diffusion model of Aβ propagation into neural grafts

MATLAB implementation for *"Microglia deliver the seeds and diffusion delivers most of the
mass: a model of amyloid-β propagation into neural grafts."*

Base MATLAB only, no toolboxes; developed and run on R2026a. MIT licence.

## Quick start

```matlab
p210_calibrate      % fit the six constants, writes p210_fitted.mat   (~4 min)
run_all             % print every number quoted in the paper          (~30 s)
make_figures        % write Figs 1-9 and S1-S3 to ../figures           (~60 s)
p210_assumed        % Table S1: assumed inputs halved and doubled
p210_irf8           % Table S2: Irf8-/- with host and graft constrained separately (~6 min)
p210_readouts       % Table S3: the observation rule                  (~25 min)
p210_lesioncases    % Table S4: lesion runs with genotype-specific baselines (~30 s)
```

`run_all('quick')` skips calibration and uses the stored fit in `p210_fitted.mat`.
The console log saved as `run_all_output.txt` is from a quick run of that kind; its
header records which it was.

## The model

Six fields on a spherically symmetric domain, with the graft occupying `0 ≤ r < Rg`
and the host `Rg < r ≤ Rout`:

| field | meaning |
|---|---|
| `m`  | free, diffusible Aβ |
| `F`  | deposited, immobile fibrillar Aβ |
| `b`  | microglia-internalised Aβ (cargo) |
| `nu` | microglial density, in multiples of homeostatic |
| `s`  | injury-derived chemoattractant |
| `c`  | number density of distinguishable deposits, per mm³ |

All three amyloid pools share one unit — the free concentration in clean tissue — so
mass is conserved between them: what a carrier takes up is removed from the pool it
came from, and what it releases is returned. Cargo is advected by the *same* discrete
operator as the cells, which is what keeps the per-carrier load `b/nu` free of
spurious extrema at the migration front.

## Files

| file | purpose |
|---|---|
| `p210_params.m` | parameter sets: `'baseline'`, `'irf8ko'`, `'depleted'`, `'aged'`, `'cx3cr1ko'`, `'nocarrier'` |
| `p210_grid.m` | finite-volume grid (planar, cylindrical or spherical) and Jacobian sparsity |
| `p210_rhs.m` | right-hand side: diffusion, chemotaxis, uptake, release, deposition; `p.cargoWithCells = 1` removes the cargo of the cells that the logistic term removes (a check, off by default) |
| `p210_solve.m` | method-of-lines driver around `ode15s`; also integrates the fluxes across the graft boundary over the solver's own time steps and keeps the graft deposit fields on a fine time grid, so that the mass budget and the onset times do not depend on the output times asked for |
| `p210_post.m` | observation operator and diagnostics: loads, densities, onset times, mass budget, length scales. The operator of the paper, Eq. (14), is the default; `p.readout = 'section'` selects the section formula with thickness `p.sectT`, `p.visExp` the steepness of the visibility factor, and `p.cargoRead` whether intracellular cargo is read as stained area |
| `p210_scales.m` | transport length scales `ell_m`, `ell_x` and `Lambda` on their own fine time grid; the peak chemotactic drift occurs in the first few days and is understated by a factor of two if read off the published output times |
| `p210_ratiostats.m` | compares a model ratio with a measured one three ways: ratio of means with Gaussian errors, log scale, and bootstrap. Graft loads are strongly right-skewed, so the first misrepresents them and the log scale is the one quoted |
| `p210_derive.m` | quantities that follow from the declared ones (`kap`, `F_h`, `c_h`, `m_c`, and the reference deposit diameter `d_ref` of the section formula) |
| `p210_lesion.m` | focal laser-lesion geometry; the Irf8⁻ᐟ⁻ run is set from the lesion data (window count 0.825 of control, chemotactic response reduced by `fchiLes`); an optional last argument changes the window baseline, the surrounding load, motility and cargo handling for `p210_lesioncases` |
| `p210_calibrate.m` | fits the six free constants to six published targets, and `fchiLes` for the Irf8⁻ᐟ⁻ lesion run |
| `p210_data.m` | measurements from the Source Data files of d'Errico et al. (2022) |
| `run_all.m` | reproduces every number quoted in the paper |
| `make_figures.m` | Figs 1–9 and S1–S3 |
| `p210_lesioncases.m` | the laser-lesion comparison with genotype-specific baselines (Table S4): the Irf8⁻ᐟ⁻ run with its own window baseline, reduced cargo per cell, reduced motility and a lower surrounding load; the Irf8⁺ᐟ⁺ run with its baseline halved and doubled |
| `p210_irf8.m` | Irf8⁻ᐟ⁻ recipients with host and graft constrained separately (Table S2): host density 0.133, 0.355, 0.825 or 1.0; the low graft density produced by a reduced graft capacity, with or without weak chemotaxis, or by reduced motility; the cargo of removed cells staying or leaving; cargo per cell at the measured 0.663. Nothing is fitted to the graft load |
| `p210_readouts.m` | how far the results depend on the observation rule (Table S3): Eq. (14), the section formula at 25 µm, the planar limit, shallower and steeper visibility curves, and intracellular cargo read as stained area, each refitted to the same three targets (`k_a`, `perPercent`, `m_seed`) |
| `p210_competition.m` | the earlier two-operator comparison (Eq. (14) against area proportional to mass with a hard threshold), in which `m_seed` is not refitted; not an equally calibrated comparison, superseded by `p210_readouts.m` and kept for the record |
| `p210_assumed.m` | each assumed input halved and doubled, one at a time: graft load, Irf8⁻ᐟ⁻ ratio and carrier share (Table S1), with two checks against published measurements |
| `p210_diag.m` | scratch diagnostic for the monomer balance |
| `smoke.m` | smoke test: solves the baseline case on a coarse time grid and prints loads, densities, carrier fraction and field minima |
| `p210_fitted.mat` | stored calibration |

## What is fitted and what is not

The reference grid has 400 cells, which puts a cell face exactly at the graft boundary
(r = 0.45 mm), and the calibration runs on that same grid. Up to v1.0.7 the reference grid
had 320 cells and the calibration 240; the boundary then sat on the nearest face, up to
5 µm from 0.45 mm, and the fitted targets were met only to about 1%. They are now met to
the printed precision. All results moved by less than 1%.

Six constants, one target each. Five are taken from the **Source Data** files published
with d'Errico et al. (2022) rather than digitised from the printed figures; the sixth,
`k_a`, is fitted to independent interstitial-Aβ depletion measurements.
Everything else is measured, derived from a cited measurement, or declared, and every
other comparison in the paper is a prediction.

| constant | value | fitted to |
|---|---|---|
| `k_a` | 0.2845 day⁻¹ | host interstitial Aβ depleted 80% at 4 weeks |
| `perPercent` | 34.76 units per 1% area | graft load 0.586% at 4 weeks — a unit conversion only |
| `chi_s` | 0.0855 mm² day⁻¹ per unit s | graft microglia 751 mm⁻² at 2 weeks (Fig. 1d) |
| `fnu_graft` | 0.271 | graft microglia 517 mm⁻² at 4 weeks (Fig. 1d) |
| `m_seed` | 4.65 × 10⁻⁴ units per deposit | BLZ945 load is 0.256 of vehicle (ED Fig. 7f,g) |
| `Q0les` | 107.1 day⁻¹ | microglia at a laser lesion rise 1.82-fold in 24 h (Fig. 3e) |

`chi_s` and `fnu_graft` fix the microglial field, which is an input to the amyloid
problem rather than a result of it.

One further number is fitted for the Irf8⁻ᐟ⁻ **lesion** run only and is used nowhere in
the grafting model: `fchiLes` = 0.19, a multiplier on `chi_s` that reproduces the
1.18-fold rise of microglia in the lesion window of Irf8⁻ᐟ⁻ animals (Fig. 3e). That run
starts from the measured window count, 0.825 of control. Up to v1.0.10 it used the
graft density ratio 0.133 with an unchanged chemotactic response, which gave a relative
microglial rise of 2.04 where 1.18 was measured.

**The aged arm fits nothing either, but it is an illustration, not a test.** Its uptake
per cell is the ex vivo proxy 0.494 of ED Fig. 4d and its host load is assumed, 4.0% of
area, with the host deposit density `c_h` and the saturation density `c_sat` scaled with
it (`p210_derive`). The 4-week ratio of 0.26 depends strongly on those assumptions:
host loads of 2, 3, 6 and 8% give 0.55, 0.36, 0.16 and 0.12; with `c_sat` kept at its
young value the ratio is 1.01; the aged host with normal uptake gives 1.01 and the aged
uptake in a young host 0.75. `run_all` prints these. Earlier
versions also fitted a reduced cargo release rate for aged carriers, because with a
mass-proportional readout the measured two-fold uptake deficit fell far short of the
observed ratio — it needed a thirty-fold loss. `p.useAgedRelease` restores the old fit,
which moves the ratio from 0.26 to 0.18 against a measured 0.177 ± 0.134; Njie et al.
(2012) support that mechanism independently (young microglia expel internalised Aβ
within about three hours without degrading it, aged microglia show no significant
expulsion), but the data do not require it.

`m_seed` has an independent estimate it was not fitted to. A loaded microglial cell
carries about one Aβ cluster (ED Fig. 4d counts 1.04 per cell) and leaves it behind
when it releases, so one release event should start one deposit of mass
`b_max/n0_3D` = 9.4 × 10⁻⁴ units. The fitted value is 0.50 of that.

**The Irf8⁻ᐟ⁻ arm fits nothing.** Its graft carrier density is imposed at the measured
0.133 of control (Fig. 2g), exactly as BLZ945's is, so the amyloid load is a prediction.

Measured inputs: `D_m` = 62.3 µm² s⁻¹ (Waters 2010); `lam_m` = 9.8 × 10⁻⁵ s⁻¹,
half-life 1.97 h (Cirrito et al. 2003); host deposit number density `c_h` = 857 mm⁻³,
from the 38.6 ± 5.7 cortical plaques per mm² of ED Fig. 6b with an Abercrombie
correction. Deposit levels are declared as **areas**.

## The observation operator

Amyloid is laid down as discrete deposits and the histological readout is the area
they cover, not the mass they contain. The model carries their number density `c` as a
sixth field and reads

```
area  =  kap * c^(1/3) * F^(2/3) * vis(F/c)
```

— `c` deposits each of mass `F/c`, each showing an area proportional to its mass to the
two-thirds, each visible once it has grown past about ten times the seed it started
from. This rule is the limit, for deposits much thinner than the section, of the
projected area of spheres in a section of finite thickness; the planar-section limit is
area proportional to mass. `p210_readouts` refits the same three targets under each of
these rules and prints what the model then gives (Table S3 of the paper). The depletion
ratios do not select between the rules: the mass-proportional rule gives 0.206 and 0.208
for BLZ945 and Irf8⁻ᐟ⁻, within one standard error of the measurements. The rules differ
mainly in the host load and the late-time graft load.

`p210_competition` is the earlier two-operator comparison. It refits `k_a` and
`perPercent` but not `m_seed`, and its two operators detect a deposit differently, so it
is not an equally calibrated comparison; it is kept for the record only.

## Headline numbers

- Between the intact graft and 87% depletion the graft load falls as `nu^0.68`
  (the response is not a single power law: the local exponent rises with depletion). Two independent
  perturbations give **0.70 ± 0.17** (Irf8⁻ᐟ⁻) and **0.67 ± 0.18** (BLZ945),
  weighted mean **0.687 ± 0.123** — sublinear at 2.6σ.
- **One out-of-sample load prediction.** Irf8⁻ᐟ⁻ 0.26 against 0.244 ± 0.061 measured,
  with no amyloid parameter fitted.
  (Charging the whole of the ED Fig. 6h per-cell cargo deficit to uptake moves the
  Irf8⁻ᐟ⁻ figure to 0.15; the two readings bracket the measurement.) The aged ratio,
  0.26 against 0.177 ± 0.134, fits nothing either but depends on assumed inputs and is
  an illustration (see above).
- **The host load barely moves when the carriers go.** At 5% of normal carrier density
  the host load is 1.05× control while the graft falls to 0.055×. Four independent
  experiments report the host unchanged: Grathwohl et al. (2009, 95–97% ablation),
  Spangenberg et al. (2016, ~80% elimination), Olmos-Alonso et al. (2016, CSF1R
  blockade) and ED Fig. 6b of the source paper itself (41.2 vs 38.6 plaques mm⁻²).
- With carriers inert the graft load is **1.6 × 10⁻¹¹%**: the largest deposit anywhere
  inside it is 0.26 of a single seed mass, against the ten seed masses a deposit needs
  to be resolvable. The bottleneck now follows from deposit size, not from a threshold.
- Graft microglia **751** mm⁻² at 2 weeks and **517** at 4, against measured 751 ± 84
  and 517 ± 32 — the overshoot and decline are reproduced.
- Carriers import **10.5%** of the Aβ crossing into the graft by 4 weeks, **15.4%** by 16;
  diffusion brings the rest. Releases up to v1.0.6 gave 0.24% and 0.95%: the boundary fluxes
  were integrated by the trapezoid rule over nine output times, which overstated the
  diffusive import just after transplantation about seventyfold.
- Screening lengths at 4 weeks: 0.797 mm clean, 0.656 mm graft, 0.404 mm peri-graft host.
  Export length `ell_x` = 0.304 mm; `Lambda` = 0.46.
- Peak chemotactic drift 92.6 µm day⁻¹ ≈ 3.9 µm h⁻¹, reached about 1.5 days after
  transplantation. Nimmerjahn et al. (2005) found 5% of microglial somata shifting
  1–2 µm h⁻¹ and no somal migration toward a lesion over 5.5 h, and Davalos et al. (2005)
  found processes converging without cell-body movement over 1–3 h, so the fitted drift is
  two to four times what the imaging supports; the paper lists this as a limitation.
  (Earlier versions of this file gave 47.6 µm day⁻¹, 0.186 mm and 0.46: those were read off
  output times a week apart, which miss the peak.)
- Host load 1.85% of area at 4 weeks; graft-to-host ratio 0.32. Grathwohl et al. (2009)
  report roughly 2% Aβ-covered area in APPPS1 neocortex at the matching age.
- Lesion window amyloid rises 3.4-fold at 6 h and 4.9-fold at 24 h, against measured
  2.94 ± 1.44 and 9.40 ± 8.59. In the Irf8⁻ᐟ⁻ run it rises 2.9-fold at 24 h against
  6.45 ± 6.24, so the baseline-normalised genotype ratio is 1.70 against a measured 1.46.

## Known limitations of this implementation

- **The lesion genotype ratio holds only under equal baselines.** The runs of the paper
  start the counting window of both genotypes at 0.073% of area, and the ratio of 24-h
  fold changes is then 1.70 against a measured 1.46. Fig. 3c,d imply 0.007% for
  Irf8⁻ᐟ⁻. With that baseline the Irf8⁻ᐟ⁻ fold change is 15.4 (measured 6.45 ± 6.24)
  and the ratio reverses to 0.32; the ratio of absolute 24-h amounts is 2.5 against a
  measured 15.0. Reduced cargo per cell and reduced motility bring the ratio of amounts
  to 8–9 and the fold change to 5.0–5.6. Halving the Irf8⁺ᐟ⁺ baseline alone raises its
  fold change from 4.9 to 8.4, so fold changes test little here (`p210_lesioncases`).
- **The lesion runs are matched at 24 h only.** The microglial accumulation at 24 h is
  fitted in both genotypes. At 6 h the modelled microglia have risen 1.70-fold against a
  measured 1.15 (Irf8⁺ᐟ⁺) and 1.15-fold against 0.75 (Irf8⁻ᐟ⁻), and the Irf8⁻ᐟ⁻ window
  amyloid 2.0-fold against 1.02 ± 0.25. The 15.0-fold ratio of absolute 24 h areas
  (Fig. 3c) is not a test: the genotypes did not start level.
- **Cx3cr1⁻ᐟ⁻ is represented by two limiting cases, neither a fit.** Those recipients
  have the same graft microglial density as controls (506 vs 517 mm⁻²) and a quarter of
  the amyloid (0.273, ED Fig. 5b,c). Switching off fibrillar uptake (`phi` = 0, the
  `'cx3cr1ko'` variant) gives 0.267, but runs against the biology: Liu et al. (2010)
  found more phagocytosis and less deposition without Cx3cr1, and d'Errico et al.
  attribute the lower graft load to that higher clearance propensity. Faster degradation
  of cargo follows that reading: `k_d` raised 24-fold (0.72 day⁻¹; 18- to 34-fold for
  the 1 s.e.m. interval) gives 0.273 at unchanged carrier density, with the host load
  11% lower, against 6% higher at `phi` = 0. Enhanced uptake alone (`phi` = 2) raises
  the graft load to 1.29.
- **The Irf8⁻ᐟ⁻ graft load depends on how the knockout is represented.** The paper's run
  applies the density measured in the graft, 0.133 of control, to host and graft alike
  and gives 0.258 (measured 0.244 ± 0.061). The source gives no cortical density, but
  the lesion window held 0.825 of the control count and each cortical plaque 0.355 of
  the control number of microglia. `p210_irf8` holds the graft density at 4 weeks at
  0.133 and varies the rest: the load ratio then ranges from 0.05 to 1.0, because the
  load follows the cargo carried into the graft and not the cells present at 4 weeks.
  A motility defect alone (about 0.05) and a reduced graft capacity alone (0.57 to 1.0)
  are excluded by the measurement; the uniform reduction and a host density of 0.355
  with reduced capacity and weak chemotaxis (0.25 to 0.29) are within one standard
  error of it.
- **Cells that the logistic term removes leave their cargo behind.** With
  `p.cargoWithCells = 1` the cargo goes with them: the 4-week control load falls from
  0.586% to 0.499% before refitting, and after refitting the carrier share is 11.0% and
  18.4% at 4 and 16 weeks. The baseline depends modestly on this choice; the Irf8⁻ᐟ⁻
  cases with a host denser than the graft depend on it strongly.
- **The observation rule is an approximation, and two results depend on it.** Eq. (14) is
  the limit, for deposits much thinner than the section, of the projected area of
  spheres in a section of thickness T: area fraction = c (π/4) d² (T + 2d/3). With the
  true thickness of 25 µm the geometry gives deposits of about 10 µm in the host at
  transplantation and 28 µm at 4 weeks, and 16 µm in the graft at 4 weeks and 32 µm at
  16 weeks, so Eq. (14) loses accuracy late. `p210_readouts` refits the same three
  targets under seven rules. The carrier share of net delivery (10–13% by 4 weeks,
  15–16% by 16 weeks), the absence of detectable deposition with inert carriers, and
  the equality of the Irf8⁻ᐟ⁻ and BLZ945 ratios hold under all of them. The aged ratio
  (0.01 to 1.7) and the 16-week graft load (1.8% to 4.7%, measured 1.92 ± 0.52%) do
  not. The planar limit, area proportional to mass, cannot reach the BLZ945 ratio; its
  closest value, 0.206, is still within one standard error of the measurement, so the
  depletion data do not select a rule.
- The host load is not measured in the source experiment, and cross-laboratory
  percentage-area comparisons are not reliable: Bader et al. (2023) give 0.08% at
  3 months for 5xFAD Aβ1-x, Grathwohl et al. (2009) about 2% for APPPS1 at 3–4 months,
  and the three cohorts within d'Errico et al. themselves span a factor of four.
- `c_sat`, the deposit density at which releases stop founding new deposits, is
  declared equal to the host density rather than measured. In the aged run it is
  therefore 20 times larger, and the aged ratio depends on it more than on anything else.
- The chemoattractant amplitude is fitted separately for the injection track and for
  the laser lesion, which are different insults.
