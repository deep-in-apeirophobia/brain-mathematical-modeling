"""Render PROVENANCE.md from frozen_params.json and results/calibration_report.json (values never typed by hand)."""

import json
import sys
from pathlib import Path

sys.dont_write_bytecode = True
HERE = Path(__file__).resolve().parent
P = json.loads((HERE / "frozen_params.json").read_text())
C = json.loads((HERE / "results" / "calibration_report.json").read_text())


def g(path):
    x = P
    for k in path.split("."):
        x = x[k]
    return x


def f(path, nd=4):
    v = g(path)
    return f"{v:.{nd}g}" if isinstance(v, (int, float)) else str(v)


inh = P["inherited"]
ROWS = [
    # (symbol, value, constraint / source, why)
    ("**Fast circuit**", "", "", ""),
    ("β, θ (all populations)", f"{f('fast.beta')}, {f('fast.theta')}", "Model B transfer function F(x) = 1/(1+e^(−4(x−0.5)))",
     "inherited; same units as Model B"),
    ("N\\*, P\\*, S\\*, V\\*, D\\* (baseline rates)",
     ", ".join(f(f"fast.{k}_star", 3) for k in "NPSVD"),
     "Model B healthy fixed point: Amy, HR, SG, VS, VTA (computed from model_b.py)",
     "healthy operating point; biases solved so the stress-free baseline sits here"),
    ("w_NP", f("fast.w_NP"), "Model B w_reg (HR ⊣ Amy)", "regulation of threat output"),
    ("w_PN", f("fast.w_PN"), "sign: acute stress impairs prefrontal function (Arnsten 2009); magnitude: declared default",
     "unconstrained; Model B and the MDD WC model have the opposite (excitatory) sign at healthy levels"),
    ("θ_N", f("fast.th_N"), "declared rule: all tonic excitation of N is BLA-relayed (carried by ι)", "removes one free bias"),
    ("w_NN", f("fast.w_NN"), f"total static loop gain of N at baseline = net amygdala loop gain of the healthy MDD WC model ({inh['L_amy']:.3f})",
     "N–P loop already supplies most of it, so w_NN is small"),
    ("ι (trait nominal)", f("traits.iota"), "solves N = N\\* at baseline", "with θ_N = 0"),
    ("k_u", f("fast.k_u"), f"standard stressor (u = 1) drives N to N_std = {f('fast.N_std')} at baseline",
     "declared: half-maximal, non-saturating threat response to the rodent standard stressor"),
    ("θ_P", f("fast.th_P"), "solves P = P\\*", ""),
    ("w_SN", f("fast.w_SN"), "Model B Amy → SG weight", ""),
    ("w_SP", f("fast.w_SP"), f"w_SN × (dlPFC⊣ACC / AMY→ACC) of the MDD WC model = w_SN × {inh['wc_dlpfc_acc_over_amy_acc']:.2f}",
     "relative strength of top-down inhibition of sgACC"),
    ("w_SS, w_SD", f"{f('fast.w_SS')}, {f('fast.w_SD')}",
     f"with θ_S = {f('fast.th_S_modelB_geometry')}: S = S\\* at m = 0 and the S low/high branches end at Model B's slow-s fold "
     f"positions in m ({inh['m_on']:.4f} / {inh['m_off']:.4f}; reproduced {f('fast.fold_m_on')} / {f('fast.fold_m_off')})",
     "transplants Model B's sgACC hysteresis onto the fast S fold. Risk: Model B's s was designed with BD alternation in view"),
    ("θ_S", f"{f('fast.th_S')} (= Model B geometry − {f('fast.th_S_shift_H3')})",
     "H3: the S low branch is the only rest state for ≥ 97.5 % of unstressed trait draws (smallest shift that achieves it)",
     ("calibration pass 2. Consequence: at the trait-mean rest state the S low branch persists for every m in [−3, 0] "
      "(no fold reachable by loss of reward drive alone; a fold at m = −0.255 under Model B's geometry)" if P['derived']['S_fold_at_rest']['m_on'] is None
      else f"calibration pass 2; folds at the trait-mean rest state: m_on = {P['derived']['S_fold_at_rest']['m_on']}, m_off = {P['derived']['S_fold_at_rest']['m_off']}")),
    ("w_VS, κ, w_DS", f"{f('fast.w_VS')}, {f('fast.kappa')}, {f('fast.w_DS')}", "Model B w_SV, κ, w_SD", ""),
    ("k_R", f("fast.k_R"), "sum of Model B's dopamine-gated inputs to VS (0.25 + 0.25)", ""),
    ("w_DV", f("fast.w_DV"), "Model B has no VS → VTA edge",
     "calibration pass 2 (pass 1 used an unsourced 0.25, which raised dD*/dm to 1.09 and put the Hopf point at g = 1.11)"),
    ("θ_V, θ_D", f"{f('fast.th_V')}, {f('fast.th_D')}", "solve V = V\\*, D = D\\* at baseline", ""),
    ("**Avoidance**", "", "", ""),
    ("v_0", f("avoid.v0"), "healthy avoidance small (task constraint)", "declared 5 %"),
    ("k_v (trait nominal)", f("traits.kv"), "v = 0.5 when threat is at the standard-stressor level (n = 1)", "declared anchor"),
    ("E_safe", f("avoid.E_safe"), "normalisation", ""),
    ("**HPA (stable)**", "", "", ""),
    ("h_0", f("hpa.h0"), "daily-mean cortisol F = 1 at baseline", "normalisation"),
    ("ρ_F, ρ_P", f"{f('hpa.rho_F')}, {f('hpa.rho_P')}", "declared defaults: cortisol feedback halves drive at baseline; regulatory (hippocampal/PFC) inhibition of PVN",
     "unconstrained magnitudes"),
    ("k_F", f("hpa.k_F"), f"standard stressor (u = 1, n = 1) doubles daily-mean cortisol (F = {f('hpa.F_std')})",
     "rodent restraint raises corticosterone several-fold for hours; daily mean ≈ 2× (declared estimate); u and n weighted equally"),
    ("H_r (trait nominal)", f("traits.Hr"), "normalisation of HPA reactivity", ""),
    ("GR ablation: γ, k_R0, k_Rd, k_deg, K_F", f"{f('gr.gamma')}/d, {f('gr.k_R0')}, {f('gr.k_Rd')}, {f('gr.k_deg')}, {f('gr.K_F')}",
     "MDD report Model 4 (γ = 0.25/h)", f"cortisol scale: F = 1 ↔ Model 4 daily mean 0.15; R_ref = {f('gr.R_ref')}"),
    ("**Plasticity (rodent kinetics, no time scaling in the primary run)**", "", "", ""),
    ("τ_q", f("slow.tau_q"), "time-scale multiplier; primary 1 (rodent days = human days), sensitivity 3 and 10", "declared scaling rule"),
    ("α_q", f("slow.alpha_q"), f"under daily standard stress q reaches 90 % of its stressed level in {f('rodent.q_t90_days')} d",
     "Vyas et al. 2002/2004: BLA hypertrophy builds within 10 d of immobilisation; 14 d = middle of the 10–21 d window"),
    ("η (trait nominal)", f("traits.eta"), f"η·q(10 d of u = 1) = {f('rodent.eta_q10')}: BLA-relayed drive +30 % after 10 d CIS",
     "order of magnitude of the reported BLA dendritic/spine increase (Vyas 2002; Mitra et al. 2005); see note 1"),
    ("λ_q = β_q E p P + ε_q at rest", f("slow.lam_q"), f"retention of q {f('rodent.q_retention_21d')} 21 d after 10 d stress (full model, with its own feedback)",
     "Vyas et al. 2004: hypertrophy persists 21 d. 70 % = the fastest decay still called 'persistent' (conservative for the feedback hypothesis)"),
    ("ε_q, β_q", f"{f('slow.eps_q')}, {f('slow.beta_q')}", f"healthy decay split {f('slow.eps_share')}/{1 - g('slow.eps_share'):.1f} between passive decay and experience-dependent extinction",
     "declared neutral prior"),
    ("τ_p", f("slow.tau_p"), "reserve recovers within ~21 d of rest (3τ)", "Radley et al. 2005"),
    ("χ_p", f("slow.chi_p"), f"p = {f('rodent.p_after_21d')} p_0 after 21 d of daily standard stress",
     "Radley et al. 2004/2005: ~20 % apical dendritic retraction in mPFC after 3 weeks restraint; see note 1"),
    ("**Reward controller (Model B healthy values)**", "", "", ""),
    ("τ_m, τ_a, k_a", f"{f('slow.tau_m')} d, {f('slow.tau_a')} d, {f('slow.k_a')}", "Model B", "allowed constraint"),
    ("g (trait nominal)", f("traits.g"), "Model B healthy g (below the Hopf point)", f"U1 linear Hopf point g_H = {P['derived']['g_hopf']:.3f}"),
    ("ξ: τ, σ", f"{f('slow.xi_tau')} d, {f('slow.xi_sigma')}", "Model B life-event OU process", ""),
    ("k_e", f("slow.k_e"), "declared unit weight (same scale as Model B's life-event input ξ)", "unconstrained"),
    ("**Slow-s ablation (Model B's s)**", "", "", ""),
    ("τ_s, w_s, θ_s, w_ms", f"{f('slow_s.tau_s')}, {f('slow_s.w_s')}, {f('slow_s.theta_s')}, {f('slow_s.w_ms')}", "Model B healthy", ""),
    ("S self-weight, s → S weight", f"{f('slow_s.w_SS')}, {f('slow_s.w_in')}", "Model B SG self-weight and s → SG weight", "θ_S re-solved for S\\*"),
    ("**Traits and inputs (declared distributions)**", "", "", ""),
    ("trait spread", f"sdlog {f('trait_sdlog')}", "all six traits log-normal, median = nominal, independent", "generic prior (CV ≈ 20 %); not chosen for any outcome"),
    ("hassles", f"OU mean {f('inputs.hassle_mu')}, SD {f('inputs.hassle_sd')}, τ {f('inputs.hassle_tau')} d, clipped ≥ 0",
     "everyday hassles ≈ 5 % of the rodent standard stressor", "declared"),
    ("chronic-stress epochs", f"Poisson {f('inputs.epoch_rate_per_year')}/yr; duration log-normal median {f('inputs.epoch_dur_median')} d (sdlog {f('inputs.epoch_dur_sdlog')}); amplitude median {f('inputs.epoch_amp_median')} (sdlog {f('inputs.epoch_amp_sdlog')})",
     "declared prior: one chronic stressor per 5 years, lasting 1–12 months, at a fraction of the rodent standard stressor", "declared before any run"),
    ("reward availability R", f"OU mean 1, SD {f('inputs.R_sd')}, τ {f('inputs.R_tau')} d", "declared", ""),
    ("**Readouts**", "", "", ""),
    ("θ_N, θ_D", f"{f('readout.theta_N')}, {f('readout.theta_D')}",
     "in 1000 unstressed (hassles only) reference subjects over 15 years: 97.5th percentile across subjects of the highest level "
     "held for the episode duration (N: 180 d; D: 7 d with S low), i.e. a 2.5 % false-positive rate per subject per 15 years",
     f"calibration passes 2–3. Daily 97.5th percentiles (pass-1 rule) would be {P['readout']['theta_N_daily_pct97.5']:.4g}, "
     f"{P['readout']['theta_D_daily_pct97.5']:.4g}; with the daily rule every trait-mean subject met the manic readout"),
    ("θ_V", f("readout.theta_V"), "2.5th percentile of daily V in the same reference population", "level qualifier of the depressive readout"),
    ("S branch", f"S > {f('readout.S_branch')}", "midpoint between the two S branches", "branch membership, not a tuned level"),
    ("durations", f"AD {f('readout.AD_days')} d, MDE {f('readout.MDE_days')} d, manic {f('readout.MAN_days')} d", "DSM measurement rules",
     "readout definitions only; no time constant was set from them"),
]


def main():
    lines = ["# Parameter provenance, Model U1", "",
             f"Rendered from `frozen_params.json` (SHA-256 in PREREG.md) by `write_provenance.py`. Every value was set by "
             f"`calibrate.py` from the rule in the third column before any outcome simulation was run. No value was chosen "
             f"to obtain an order of onset, a lag, a DSM duration, an AD → MDD conversion rate or a bipolar episode "
             f"statistic.", "",
             "| Parameter | Value | Constraint / source | Why / note |", "| --- | --- | --- | --- |"]
    for r in ROWS:
        lines.append("| " + " | ".join(r) + " |")
    k = C["rodent"]
    lines += ["", "## Calibration checks (results/calibration_report.json)", "",
              f"- Rodent protocols reproduced: q after 10 d = {k['q_after_10d']:.3f} (η·q = {k['eta_q10']:.3f}); "
              f"q retention 21 d after = {k['q_retention_after_21d_recovery']:.3f}; p after 21 d stress = {k['p_after_21d']:.3f}, "
              f"after 21 d recovery = {k['p_after_21d_recovery']:.3f}; q under continuous stress (120 d) = {k['q_continuous_120d']:.3f}.",
              f"- Single 1-day standard stressor (trait mean, from rest): fraction of the peak excursion left on days +1..+3: "
              f"N {', '.join(f'{x:.3f}' for x in C['single_stressor_N_excursion_fraction_day+1..+3'])}; "
              f"cortisol {', '.join(f'{x:.3f}' for x in C['single_stressor_F_excursion_fraction_day+1..+3'])}.",
              f"- Unique stable state at trait means: spread of final states from 36 starts, u = 0: "
              f"{json.dumps({a: round(b, 6) for a, b in C['slow_final_spread_u0.0'].items()})}; "
              f"u = hassle mean: {json.dumps({a: round(b, 6) for a, b in C['slow_final_spread_u' + str(P['inputs']['hassle_mu'])].items()})}.",
              f"- Fast fixed point unique at baseline (spread from 200 random starts): "
              f"{C['fast_fixed_point_spread_u0.0']:.2e} (u = 0), {C['fast_fixed_point_spread_u1.0']:.2e} (u = 1).",
              f"- Healthy trait-mean subjects with everyday hassles, 15 years: {json.dumps(C['healthy_trait_mean_15y'])}.",
              f"- Reference population readout rates (by construction of the percentiles some subject-days exceed the thresholds): "
              f"{json.dumps(C['healthy_reference_population']['readout_rates_in_reference_population'])}.",
              f"- Linear Hopf point of the reward controller at trait means: dD\\*/dm = {P['derived']['dD_dm']:.3f}, "
              f"g_H = {P['derived']['g_hopf']:.3f} (Model B: dVTA\\*/dm = {inh['dVTA_dm']:.3f}, Hopf 1.47)."]
    lines += ["", "## Departures from the synthesis formulae, decided before any outcome run", "",
              "1. **Placement of q.** The synthesis's reduced equation puts q only on N's self-recurrence, "
              "I_N = w_NN(1 + ηq)N + .... With the inherited loop gain, w_NN·N\\* ≈ 0.01, so q would have almost no effect. "
              "Sol's full-model equation puts q on the BLA → BNST channel, which carries the threat inputs. The reduced form used here "
              "is I_N = (1 + ηq)(w_NN N + k_u u + ι) − p w_NP P + θ_N. The literal form is kept as an ablation in Simulation 1.",
              "2. **Units of n.** u is in standard-stressor units. Threat output is converted to the same units, "
              "n = [(N − N_0)/(N_std − N_0)]_+, so that u + n (q drive) and the HPA drive add commensurable quantities.",
              "3. **Avoidance anchor.** σ(k_v(N̄ − N_0)) would give 50 % avoidance at baseline. The implemented form is "
              "v = 1/(1 + exp(c_v − k_v n)) with v(0) = v_0 = 0.05.",
              "4. **References.** N_0, N_std and F_0 are population values at the stress-free baseline (trait means). "
              "D_0 and R_e0 are each subject's own values at rest (hassles at their mean, m = a = 0), so m = 0 is each subject's equilibrium.",
              "5. **HPA** is a quasi-steady algebraic daily mean, because CRH, ACTH and cortisol time constants are far below one day. "
              "In the GR ablation the GR level is dynamic and scales the cortisol feedback.",
              "6. **Numerics.** The slow step is 0.2 d (calibration 0.1 d). The fast solver is Newton from the previous fixed point, accepted only "
              "when the result is a stable fixed point within 0.05 of the previous one; otherwise the fast dynamics are relaxed "
              "from the previous point (branch tracking). Checked against pure relaxation: identical to 5e-7. Statistics at dt = 0.2 "
              "agree with dt = 0.05 to within 1 % (days on the S high branch, days with D above 0.35).",
              "",
              "## Calibration iterations (before freezing; no outcome simulation had been run)", ""]
    lines += [f"- {x}" for x in P.get("calibration_notes", [])]
    lines += ["- Correction to the pass-1 note: 38 % came from a 120-subject diagnostic; the 2000-draw H3 check gives 34 %."]
    h3 = C.get("H3_healthy_population_branch", {})
    lines += [f"- H3 result: fraction of 2000 unstressed trait draws with a unique low S state at rest: "
              f"{h3.get('frac_unique_low_before', float('nan')):.3f} before, {h3.get('frac_unique_low_after', float('nan')):.3f} after "
              f"(θ_S lowered by {h3.get('delta', float('nan')):.4f}).", "",
              "Note 1. The 30 % (BLA) and 20 % (mPFC) remodelling magnitudes are taken as round values; see REPORT.md for the "
              "check against the papers."]
    (HERE / "PROVENANCE.md").write_text("\n".join(lines) + "\n")


if __name__ == "__main__":
    main()
