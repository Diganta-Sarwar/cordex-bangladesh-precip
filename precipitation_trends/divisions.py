import os

import matplotlib.pyplot as plt
import pandas as pd
import pymannkendall as mk

os.makedirs("figures", exist_ok=True)


OUT = "figures/"
DIVS = ["Dhaka", "Chittagong", "Rajshahi", "Khulna", "Barishal", "Sylhet"]


SEASONS = {"MAM": [3, 4, 5], "JJAS": [6, 7, 8, 9], "ON": [10, 11], "Annual": list(range(1, 13))}
STYLE = {
    "CHIRPS": dict(color="black", marker="o", short="CHIRPS"),
    "APHRODITE": dict(color="dimgray", marker="s", short="APHRODITE"),
    "RegCM4.7": dict(color="tab:blue", marker="^", short="RegCM4.7"),
    "COSMO-crCLIM": dict(color="tab:red", marker="D", short="COSMO"),
    "REMO2015": dict(color="tab:green", marker="v", short="REMO"),
}


def yearly_mean(df, months):
    """Average selected months within each calendar year for the six historical divisions."""
    return df[df["month"].isin(months)].groupby("year")[DIVS].mean().loc[1981:2015]


recs = []


def plot_division_ts(d):
    fig, axes = plt.subplots(2, 2, figsize=(14, 9))
    for ax, (s, months) in zip(axes.ravel(), SEASONS.items()):
        for name, st in STYLE.items():
            y = yearly_mean(daily[name], months)[d]
            yrs = y.index.values
            r = mk.original_test(y.values)
            ax.plot(yrs, y.values, color=st["color"], marker=st["marker"], ms=3, lw=0.9, alpha=0.6)
            ax.plot(
                yrs,
                r.intercept + r.slope * (yrs - yrs[0]),
                "--",
                color=st["color"],
                lw=2,
                label=f"{st['short']}: {r.slope * 10:+.2f} mm/day/decade (p={r.p:.2f})",
            )
            recs.append(
                dict(
                    division=d,
                    season=s,
                    dataset=name,
                    slope_mm_day_decade=r.slope * 10,
                    p=r.p,
                    mean_mm_day=y.mean(),
                )
            )
        ax.set_title(s)
        ax.grid(alpha=0.3)
        ax.legend(fontsize=7.5, loc="best")
    for ax in axes[:, 0]:
        ax.set_ylabel("Division-mean precipitation (mm/day)")
    for ax in axes[1, :]:
        ax.set_xlabel("Year")
    fig.suptitle(f"{d} division: mean precipitation and Theil-Sen trends, 1981-2015", fontsize=13)
    fig.tight_layout()
    return fig


daily = {n: pd.read_csv(f"data/daily_division_mean_{n}.csv") for n in STYLE}
for d in DIVS:
    fig = plot_division_ts(d)
    fig.savefig(OUT + f"trend_timeseries_{d}.png", dpi=300, bbox_inches="tight")
    plt.show()

tr_ts = pd.DataFrame(recs)
tr_ts.to_csv(OUT + "division_trends_mm_day_decade.csv", index=False)
