"""Geometry of the cellular mode and the distribution profile of section 3."""

from saddle import np, diff, cdf_gap
import matplotlib.pyplot as plt


def plot():
    fig, (a, b) = plt.subplots(
        1, 2, figsize=(11.4, 4.7), gridspec_kw={"width_ratios": [1, 1.16]}
    )
    blue = "#17364d"
    green = "#047769"
    orange = "#bc5425"
    theta = np.linspace(-np.pi / 2, 1.5 * np.pi, 420)
    x, y = np.meshgrid(theta, theta)
    H = np.cos(x) + np.cos(y)
    V = np.cos(x) - np.cos(y)
    a.contourf(
        x, y, H, levels=[-3, -0.26, 0.26, 3], colors=["#eaeff5", "#f6dbc3", "#deefec"]
    )
    a.contour(x, y, H, levels=[0], colors=[blue], linewidths=1, linestyles="--")
    a.contour(x, y, H + 0.13 * V, levels=[0], colors=[green], linewidths=2)
    a.scatter([0, np.pi], [np.pi, 0], s=43, color=orange)
    a.set_aspect("equal")
    a.set_xticks([0, np.pi], ["0", "π"])
    a.set_yticks([0, np.pi], ["0", "π"])
    z = np.linspace(-7, 7, 701)
    b.plot(z, diff(z), color=blue, lw=2.3, label="limit B")
    for s, c in [(0.125, orange), (0.03125, green)]:
        u = np.linspace(0.02, 7, 42)
        v = np.array([cdf_gap(s, j) for j in u])
        b.scatter(
            np.r_[-u, u],
            np.r_[-v, v],
            s=10,
            alpha=0.78,
            color=c,
            label=f"s = 1/{round(1 / s)}",
        )
    b.set_xlabel("Vorticity divided by s", color=blue)
    b.set_ylabel("Scaled distribution difference", color=blue)
    b.legend(frameon=False, fontsize=10)
    b.grid(axis="y", lw=0.45, color="#b6ccd0")
    b.set_axisbelow(True)
    for ax, label in [(a, "Splitting the saddles"), (b, "The transport profile")]:
        ax.set_title(label, color=blue, fontsize=14, pad=12, weight="bold", loc="left")
        ax.tick_params(colors=blue)
        for spine in ax.spines.values():
            spine.set_color("#b7c6d3")
    fig.subplots_adjust(left=0.03, right=0.98, bottom=0.23, top=0.87, wspace=0.24)
    fig.text(
        0.5,
        0.035,
        "Left: zero contours before (dashed) and after an imbalance of 0.13.   Right: rescaled CDF gaps from quadrature.",
        ha="center",
        color=blue,
        fontsize=10,
    )
    fig.savefig("saddles.png", dpi=185)


if __name__ == "__main__":
    plot()
