"""Shared performance, different standards; a skill jump briefly helps both."""

import numpy as np
import style
from style import plt, HEALTHY, PERFECTIONIST, MUTED, INK_2
from model import expectile, success_rate, ratchet


def main():
    rng = np.random.default_rng(104)
    tasks, people, jump, gain = 1400, 1200, 300, 0.12
    mu = np.where(np.arange(tasks) < jump, 0.0, 1.5)
    noise = rng.standard_normal((tasks, people))
    stationary_tasks, stationary_people = 6000, 256
    stationary_noise = rng.standard_normal((stationary_tasks, stationary_people))
    t = np.arange(1, tasks + 1)
    fig, axes = plt.subplots(3, 1, figsize=(6.2, 6.4), constrained_layout=True)
    axes[0].plot(t, mu + noise[:, 0], color=MUTED, alpha=.45, lw=.55, label="Performance (shared)")
    out = {"settings": {"tasks": tasks, "people": people, "jump_task": jump + 1,
                        "mu_before": 0, "mu_after": 1.5, "sigma": 1, "gain": gain, "seed": 104,
                        "stationary_tasks": stationary_tasks, "stationary_people": stationary_people,
                        "boost_window": 20, "late_window": 300}, "groups": {}}
    for tau, color, label in [(.5, HEALTHY, "Balanced"), (.9, PERFECTIONIST, "Perfectionist")]:
        s, ok = ratchet(noise, tau, gain=gain, mu=mu, initial=-1.0)
        p, e = float(success_rate(tau)), float(expectile(tau))
        rate = ok.mean(axis=1)
        axes[0].plot(t, s[:, 0], color=color, lw=1.1, label=f"{label} standard")
        axes[0].plot(t, mu + e, color=color, ls=":", lw=1.2)
        _, stationary_ok = ratchet(stationary_noise, tau, gain=gain, initial=-1.0)
        cumulative = np.cumsum(stationary_ok.mean(axis=1)) / np.arange(1, stationary_tasks + 1)
        axes[1].plot(np.arange(1, stationary_tasks + 1), cumulative, color=color)
        axes[1].axhline(p, color=color, ls=":", lw=1)
        axes[1].text(6100, p, f"{label}: p* = {p:.2f}", color=color, va="center", fontsize=8,
                     bbox=dict(fc="white", ec="none", pad=1))
        window = 20
        smooth = np.convolve(rate, np.ones(window) / window, mode="valid")
        axes[2].plot(t[window - 1:], smooth, color=color)
        axes[2].axhline(p, color=color, ls=":", lw=1)
        axes[2].text(tasks + 15, p, label, color=color, va="center", fontsize=8,
                     bbox=dict(fc="white", ec="none", pad=1))
        out["groups"][label.lower()] = {
            "tau": tau, "expectile": e, "analytic_p": p,
            "pre_success": float(ok[220:jump].mean()),
            "boost_success": float(ok[jump:jump + 20].mean()),
            "late_success": float(ok[-300:].mean()),
            "late_standard": float(s[-300:].mean()),
            "post_target": float(1.5 + e),
            "sample_standard": s[:, 0].tolist(),
            "ensemble_success": rate.tolist(),
            "stationary_cumulative_success": cumulative.tolist()}
    axes[0].set(title="(a) Performance and standards over tasks", ylabel="Performance / standard",
                xlim=(1, tasks), ylim=(-3.2, 7.4))
    axes[0].legend(loc="upper left", ncol=3, fontsize=7, frameon=True, facecolor="white",
                   edgecolor="none", framealpha=1)
    axes[0].text(.99, .04, "Dotted lines: moving expectile targets", transform=axes[0].transAxes,
                 ha="right", color=INK_2, fontsize=7)
    axes[1].set(title="(b) Cumulative success fraction without training", xlabel="Task, separate run without training",
                ylabel="Cumulative success fraction", xlim=(1, 8700), ylim=(0, .95))
    axes[2].set(title="(c) Success fraction before and after a skill increase", xlabel="Task",
                ylabel="Recent success fraction", xlim=(1, tasks + 210), ylim=(0, 1))
    for ax in (axes[0], axes[2]):
        ax.axvline(jump + 1, color=INK_2, ls="--", lw=.8)
    axes[2].text(jump + 25, .92, "Skill improves", color=INK_2, fontsize=8)
    out["sample_performance"] = (mu + noise[:, 0]).tolist()
    style.save(fig, "sim1_ratchet")
    style.save_results("sim1_ratchet", out)


if __name__ == "__main__":
    main()
