# Vibration Trend Classification and Onset Estimation

Entry for make.fun's "Vibration Trend Classification and Onset Estimation"
bounty ($20 USDC, winner-take-all). Python 3.13 standard library only, no
dependencies. `main.py` reads one JSON line per case from
`MAKEFUN_INPUT_DIR` (default `/input`), writes one JSON line per case to
`MAKEFUN_OUTPUT_DIR` (default `/output`) with keys exactly `label` and
`onset_time`.

## Labels

`no_change`, `insufficient_data`, `sustained_rise`, `step_stable`,
`spike_recovery`.

## How it works

All analysis is done in log10 space (the data is log-scale: baselines span
0.03–78, floor readings sit at ~0.02–0.12).

1. **Floor removal.** Inactive periods log a tight low cluster. It is found
   two ways: the largest gap in the lower 60% of sorted log values, and a
   2-means fallback (centres initialised at the 10th/90th percentiles, so a
   minority floor is not missed). A candidate is only removed if it is
   interleaved with, or much sparser than, the active readings, and it does
   not continue past the end of the active readings (that last guard is what
   stops a spike's baseline from being mistaken for floor).
2. **Rules A/B.** Fewer than 15 active readings, or an active span under 14
   days, is `insufficient_data`.
3. **Detection.** A 5-point median filter (glitch-proof), then a mean scan
   (prefix sums) with verification at *every* index whose shift clears 0.05
   dex — edge-triggering alone misses monotone rises, whose shift stays
   above threshold. Verification requires a persistent, continuous elevation
   (the lower quartile of the combined post+later stretch must clear
   baseline by 0.03 dex, so a cycle peak before the real change is rejected)
   and a separate spike path (peak, at least 3 elevated readings, recovery).
4. **Refinement and confirmation.** A piecewise constant+linear fit pins the
   breakpoint; candidates failing the pre/post count and span requirements
   are re-scanned. A clear departure only at the very end (rule C) is
   `insufficient_data`.
5. **Classification.** Five binned post-change medians: a spike is a peak
   that returns near baseline; a rise keeps climbing (late bins above early
   bins); otherwise it is a step.
6. **Onset.** For rises/steps, the last time a centred 3-median of the raw
   log values sat at baseline before the sustained departure, searched in a
   ±15-day window around the refine/trigger anchors. For spikes, the first
   reading that clearly leaves baseline.

## Verification

- Practice set (kit checker): **8/8** — dev-1 and dev-4 onsets exact to the
  printed precision; dev-6 and dev-7 within tolerance.
- 50 synthetic cases mimicking the generator (all 5 labels, floor periods,
  glitches, transients, cycles, gaps, two-stage rises, ramps, overshoots,
  rules B/C edges): 32/50. Remaining misses are mostly onset precision on
  very slow rises and small steps under wide cycles.
- Performance: 0.20 s (n=30,000, plain rise) and 0.34 s (n=30,000, strong
  cycles + interleaved floor + slow rise) per case — well inside the 1.2 s
  cap. Deterministic: byte-identical outputs across runs.
