# H∞ arm for the 12-split restricted linear study — design record (before tuning)

Written 2026-12-29, before any H∞ proposal is scored on development or validation data.
Handoff evidence: Layout B 418121f (SHA256SUMS verified, smoke-linear and smoke-main PASS).

## Question and comparator
Does a diagonal PID whose gains come from structured H∞ synthesis track better than the
paper's diagonal LQI cost-factor design (CD), at the same budget, development data,
validation rule and activity cap? CF (full cost factors) is reported alongside, as in the paper.

## Controller and interface
Same static 4×12 LQID path as CD: u = feedforward + K [ξ; e; ė], K diagonal per block
(K_I, K_P, K_D on each axis). Same plant, measurements, references, timing, lag, RLS
allocator, integrator gating, initial conditions and stop guards. No extra dynamics.

## Synthesis (fixed, not tuned)
Per axis i, plant G_i(s) = 1/((I_0i s² + k_i s)(0.02 s + 1)). Gains solve
min max(‖W1 dmax T_d→e‖∞, ‖κ σ/u_lim T_n→u‖∞) s.t. ‖W3 T_i‖∞ ≤ 1, Hurwitz,
with W1 = (s/2+ω_b)/(s+1e-3 ω_b), W3 = (2.1τs+0.2)/(τs+1), τ = 0.004 s,
dmax = (15, 0.5, 0.5, 0.1), u_lim = (20.6, 0.5, 0.5, 0.1), σ² = (1e-3, 1e-5, 1e-5, 1e-5).
Solver: epigraph SLSQP on 260 frequencies, checked on 1,500 (hinf_design.py, fast=True,
sha256 recorded in the run receipts). A failed synthesis counts as a decode rejection (100, no flights).

## Free variables, bounds, center
x ∈ [−1,1]⁸, (ω_b,i, κ_i) = center × 10^x (the same 10^x convention as CD).
Dimension d = 8. Center = the HINF4 weights from the earlier V4 initial-fit tuning
(17 s training flight and random case 1200, at 0 and 8 ms; 7,206 proposals; no validation).
**Disclosure:** this is a warm start from preliminary work on V4 data that are not in the
Layout B development roster. CD's center (historical seed-85 diagonal x) has the same kind of origin.
ω_b center (7.73, 5.04, 3.36, 0.658) rad/s; κ center (0.839, 0.0403, 0.0208, 0.0177).

## Search and budget (archived fit.py, unchanged)
Population 16, identity covariance, stable sort, clipping penalty for adaptation only.
Seeds default_rng([526202, i, family=2, stage, start, phase, d=8]); σ = 0.08√(12/8) in
phase 0 and 0.04√(12/8) in phase 1. Stages 0–3: 322, 966, 3,006, 7,206 proposals per split.
**Difference from CD:** CD's stage 0 is the shared diagonal stage; H has no shared stage in its
own parameterization, so H stage 0 is two starts × 161 proposals, phase 0 only, from its own
center (the same count and structure as CD's own stage 0). Total charged: 7,206 per split, as CD.
Admission: sampled hover spectral radius < 1 at 0 and 4 ticks (archived fx.radii).
Every initial point, duplicate, rejection and partial generation is charged as in the archive.

## Validation and selection
Archived offers (21 slots × 16 cases per split) and archived validation code.
Activity cap: the split's historical diagonal reference K0 (D stage 0 slot 0) — the same cap
CD and D use. Choose the H offer with the smallest validation Je among valid offers with
mean validation V ≤ cap; ties by V, then stage, then slot. Only H offers are candidates.
**Exclusion rule:** if no H offer on a split meets the cap, that split has no H design; it is
reported as such and counted as a failure for H, not filled with another design.

## Freeze and test
All 12 splits are tuned, validated and selected, and the selections hashed, before the
evaluator package is opened. N1 and N2 reported separately, paired with CD (and CF) by split
and scenario, with stops, denominators, axis errors and activity, using the archived crossed
bootstrap. No retuning after any panel is seen.

## Compute (measured)
≈0.67 s per H proposal (0.65 s synthesis, 4 flights 0.02 s) → ≈1.3 h per split per core,
≈16 core-hours for 12 splits (≈8 h on 2 cores). CD and CF reference fits: under 1 h together.
