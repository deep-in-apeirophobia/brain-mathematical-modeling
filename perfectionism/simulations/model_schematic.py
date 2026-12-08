"""Diagram of the exact update loop and the optional avoidance gate."""

import style
from style import plt, HEALTHY, PERFECTIONIST, TREATED, INK_2


def main():
    fig, ax = plt.subplots(figsize=(6.2, 3.7), constrained_layout=True)
    ax.set(xlim=(0, 10), ylim=(0, 6))
    ax.axis("off")
    def box(x, y, text, color):
        ax.text(x, y, text, ha="center", va="center", fontsize=8.5,
                bbox=dict(boxstyle="round,pad=.6", fc="white", ec=color, lw=1.3))
    def arrow(a, b, text=None, rad=0):
        ax.annotate("", xy=b, xytext=a, arrowprops=dict(arrowstyle="->", color=INK_2,
                    lw=1.1, connectionstyle=f"arc3,rad={rad}"))
        if text:
            ax.text((a[0]+b[0])/2, (a[1]+b[1])/2+.18, text, ha="center", fontsize=7.5)
    box(1.3, 4.7, "Performance\n" + r"$r_t=\mu+\sigma\varepsilon_t$", HEALTHY)
    box(4.8, 4.7, "Compare with standard\n" + r"$r_t\geq S_t$ ?", HEALTHY)
    box(8.5, 4.7, "Success / failure", PERFECTIONIST)
    box(7.8, 2.8, "Update standard\n" + r"raise: $\alpha_+$ / lower: $\alpha_-$", PERFECTIONIST)
    box(7.8, .8, "Mood\n" + r"success: $+1$ / failure: $-\lambda$", PERFECTIONIST)
    box(2.2, .8, "Next task: attempt or avoid?\n" + r"$\hat p-\lambda(1-\hat p)>-c$", TREATED)
    arrow((2.45, 4.7), (3.25, 4.7))
    arrow((6.4, 4.7), (7.35, 4.7))
    arrow((8.5, 4.35), (8.0, 3.35))
    arrow((9.2, 4.4), (9.0, 1.3), rad=-.22)
    arrow((6.2, 2.8), (4.7, 4.05), rad=-.3)
    arrow((6.0, .8), (4.2, .8))
    arrow((1.3, 1.35), (1.3, 4.0))
    ax.text(1.42, 2.7, "Attempt", ha="left", va="center", fontsize=7.5)
    ax.text(3.85, 2.55, "Success history updates p̂.\nAvoidance freezes p̂ and S.\nAvoidance outcome: −c.",
            ha="center", va="center", color=INK_2, fontsize=8)
    # The gate uses expected outcome, not the smoothed mood variable itself.
    ax.text(4.8, -.02, "Gate uses expected feeling; smoothed mood is an output.", ha="center", color=INK_2, fontsize=7)
    style.save(fig, "model_schematic")
    style.save_results("model_schematic", {"gate": "p_hat-lambda*(1-p_hat)>-c", "avoidance_outcome": "-c"})


if __name__ == "__main__":
    main()
