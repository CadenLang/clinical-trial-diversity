"""
Demographic representation in pivotal trials for FDA novel drug approvals, 2018-2025.
Source: FDA CDER Drug Trials Snapshots (DTS) annual summary reports (per-drug tables).
Benchmark: US Census Bureau QuickFacts, Vintage 2025 population estimates.

Pipeline: load -> parse/clean values -> de-duplicate -> drop empty rows ->
harmonise therapeutic areas -> compute participation-to-prevalence ratios (PPR) ->
flag -> aggregate (overall, by year, by area, by US enrollment) -> figures.
Each step logs rows remaining (audit table).
"""
import re, sys, json
import numpy as np, pandas as pd
from scipy import stats
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap, TwoSlopeNorm

RAW = sys.argv[1] if len(sys.argv) > 1 else "raw_dts_2018_2025.psv"
OUT = sys.argv[2] if len(sys.argv) > 2 else "out"
import os; os.makedirs(OUT, exist_ok=True)

CENSUS = {"female": 50.9, "white": 72.3, "black": 13.5, "asian": 6.9,
          "hispanic": 20.5, "65plus": 18.9}           # QuickFacts V2025, %
GROUPS = ["female", "white", "black", "asian", "hispanic", "65plus"]
LABEL = {"female": "Women", "white": "White", "black": "Black", "asian": "Asian",
         "hispanic": "Hispanic", "65plus": "Age 65+"}
audit = []
def log(step, df, note=""):
    audit.append({"step": step, "rows": len(df), "note": note})

# 1. Load ------------------------------------------------------------------
df = pd.read_csv(RAW, sep="|", dtype=str, keep_default_na=False)
df.columns = [c.replace("pct_", "") for c in df.columns]
log("1. Load raw per-drug rows (8 annual reports)", df)

# 2. Parse values -----------------------------------------------------------
MISSING = {"", "NA", "NR", "N/A", "-"}
nonstd_age = 0
def parse(v, col):
    global nonstd_age
    v = v.strip().rstrip("%").strip()
    if v in MISSING: return np.nan
    if v.startswith("<"): return 0.5           # "<1" -> midpoint 0.5
    if "(" in v:                                # e.g. "55.2 (>= 45 years)": not a 65+ share
        if col == "65plus": nonstd_age += 1
        return np.nan
    return float(v)
for c in ["total_N", "US"] + GROUPS:
    df[c] = [parse(v, c) for v in df[c]]
df["year"] = df["year"].astype(int)
log("2. Parse to numeric", df,
    f"'<1'->0.5; NR/NA/-/blank->missing; {nonstd_age} age values with non-65 cut-off set to missing")

# 3. De-duplicate -----------------------------------------------------------
before = len(df)
df = df.drop_duplicates(subset=["year", "trade_name"] + GROUPS)
log("3. Drop exact duplicate rows", df, f"{before-len(df)} removed")

# 4. Drop rows with no demographic data --------------------------------------
before = len(df)
df = df[df[["white", "black", "asian", "hispanic", "65plus"]].notna().any(axis=1)]
log("4. Drop rows with no race/ethnicity/age data", df, f"{before-len(df)} removed")

# 5. Harmonise therapeutic area -----------------------------------------------
def area(raw):
    r = raw.lower()
    if r.startswith("manual:"):
        return {"ONC": "Oncology", "CMB": "Cardio-metabolic & blood",
                "NEU": "Neurology & psychiatry", "INF": "Infectious disease",
                "IMM": "Immunology & respiratory", "OTH": "Other"}[raw[7:]]
    if "cancer" in r: return "Oncology"
    if "heart" in r: return "Cardio-metabolic & blood"
    if "neuro" in r: return "Neurology & psychiatry"
    if "infect" in r: return "Infectious disease"
    if "autoimmune" in r: return "Immunology & respiratory"
    return "Other"
df["area"] = df["area_raw"].map(area)
log("5. Map to 6 harmonised therapeutic areas", df,
    "FDA review-division headings (2021-25) mapped; 2018-20 classified from indication")

# 6. PPR + flags ---------------------------------------------------------------
df["sex_specific"] = df["female"].isin([0, 100])
for g in GROUPS:
    s = df[g].where(~df["sex_specific"]) if g == "female" else df[g]
    df[f"ppr_{g}"] = s / CENSUS[g]
    df[f"flag_{g}"] = pd.cut(df[f"ppr_{g}"], [-np.inf, 0.75, 1.25, np.inf], right=False,
                             labels=["under", "adequate", "over"])
log("6. Compute PPR vs Census and flag (<0.75 / 0.75-1.25 / >1.25)", df,
    f"{int(df.sex_specific.sum())} sex-specific programs excluded from the women PPR")
df.to_csv(f"{OUT}/dts_clean_2018_2025.csv", index=False)

# 7. Summaries ---------------------------------------------------------------
res = {"n_programs": len(df), "years": df.year.value_counts().sort_index().to_dict()}
overall = []
for g in GROUPS:
    p = df[f"ppr_{g}"].dropna()
    overall.append({"group": LABEL[g], "n": len(p), "census_pct": CENSUS[g],
                    "median_share": round(df.loc[p.index, g].median(), 1),
                    "median_ppr": round(p.median(), 2),
                    "pct_under": round((p < .75).mean()*100, 0),
                    "pct_adequate": round(((p >= .75) & (p < 1.25)).mean()*100, 0),
                    "pct_over": round((p >= 1.25).mean()*100, 0)})
overall = pd.DataFrame(overall); overall.to_csv(f"{OUT}/summary_overall.csv", index=False)

by_year = df.groupby("year")[[f"ppr_{g}" for g in GROUPS]].median().round(2)
by_year.columns = [LABEL[g] for g in GROUPS]
by_year.to_csv(f"{OUT}/summary_by_year.csv")
trend = []
for g in GROUPS:
    d = df[["year", f"ppr_{g}"]].dropna()
    rho, p = stats.spearmanr(d.year, d[f"ppr_{g}"])
    trend.append({"group": LABEL[g], "spearman_rho": round(rho, 2), "p": round(p, 3), "n": len(d)})
trend = pd.DataFrame(trend); trend.to_csv(f"{OUT}/trend_tests.csv", index=False)

by_area = df.groupby("area")[[f"ppr_{g}" for g in GROUPS]].median().round(2)
by_area.columns = [LABEL[g] for g in GROUPS]
by_area.insert(0, "n_programs", df.groupby("area").size())
by_area_under = df.groupby("area")[[f"ppr_{g}" for g in GROUPS]].agg(
    lambda s: round((s.dropna() < .75).mean()*100)).set_axis([LABEL[g] for g in GROUPS], axis=1)
by_area.to_csv(f"{OUT}/summary_by_area.csv"); by_area_under.to_csv(f"{OUT}/pct_under_by_area.csv")

# US-enrollment effect
u = df[df.US.notna()].copy()
u["us_majority"] = np.where(u.US >= 50, ">=50% US", "<50% US")
us_tab = u.groupby("us_majority")[["black", "asian", "hispanic", "white"]].median().round(1)
us_tab.insert(0, "n_programs", u.groupby("us_majority").size())
us_tab.to_csv(f"{OUT}/summary_by_us_share.csv")
us_corr = {g: [round(x, 3) for x in stats.spearmanr(u.dropna(subset=[g]).US, u.dropna(subset=[g])[g])]
           for g in ["black", "asian", "hispanic"]}
res.update({"us_programs": len(u), "us_median": u.US.median(),
            "us_pct_majority": round((u.US >= 50).mean()*100), "us_corr": us_corr,
            "zero_65": int((df["65plus"] == 0).sum()),
            "n_65": int(df["65plus"].notna().sum())})
pd.DataFrame(audit).to_csv(f"{OUT}/audit_table.csv", index=False)
json.dump(res, open(f"{OUT}/misc.json", "w"), indent=1, default=str)

# 8. Figures ------------------------------------------------------------------
INK, INK2, GRID, BASE = "#191919", "#666666", "#e7e7e7", "#c2c2c2"
plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 9, "axes.edgecolor": BASE,
                     "axes.labelcolor": INK2, "xtick.color": INK2, "ytick.color": INK2,
                     "axes.spines.top": False, "axes.spines.right": False})

# Fig 1: per-program PPR distribution by group
fig, ax = plt.subplots(figsize=(6.5, 3.2), dpi=200)
ax.axhspan(0.75, 1.25, color="#efefef", zorder=0)
ax.axhline(1, color=BASE, lw=1, zorder=1)
rng = np.random.default_rng(1)
for i, g in enumerate(GROUPS):
    p = df[f"ppr_{g}"].dropna().clip(lower=0.02)
    ax.scatter(i + rng.uniform(-.28, .28, len(p)), p, s=9, color="#257de0", alpha=.35, lw=0, zorder=2)
    m = df[f"ppr_{g}"].median()
    ax.plot([i-.34, i+.34], [m, m], color=INK, lw=2, zorder=3)
    ax.text(i+.36, m, f"{m:.2f}", va="center", fontsize=8, color=INK)
ax.set_yscale("log"); ax.set_ylim(0.02, 12)
ax.set_yticks([0.05, 0.1, 0.25, 0.5, 1, 2, 4, 8]); ax.set_yticklabels(["0.05", "0.1", "0.25", "0.5", "1", "2", "4", "8"])
ax.set_xticks(range(len(GROUPS))); ax.set_xticklabels([LABEL[g] for g in GROUPS], color=INK)
ax.set_ylabel("Participation-to-prevalence ratio (log)")
ax.grid(axis="y", color=GRID, lw=.6); ax.set_axisbelow(True)
ax.text(5.9, 1.0, "adequate\n0.75–1.25", fontsize=7, color=INK2, va="center")
ax.set_xlim(-.6, 6.6)
ax.set_title("Figure 1. PPR per approval program, 2018–2025 (bar = median; zeros shown at floor)",
             loc="left", fontsize=9, color=INK)
fig.tight_layout(); fig.savefig(f"{OUT}/fig1_ppr_by_group.png"); plt.close(fig)

# Fig 2: median PPR by year
COL = {"black": "#257de0", "hispanic": "#f47230", "asian": "#00b894", "65plus": "#f2a600"}
fig, ax = plt.subplots(figsize=(6.5, 3.0), dpi=200)
ax.axhspan(0.75, 1.25, color="#efefef", zorder=0)
for g, c in COL.items():
    y = by_year[LABEL[g]]
    ax.plot(y.index, y.values, color=c, lw=2, marker="o", ms=4, label=LABEL[g],
            markeredgecolor="white", markeredgewidth=1)
    ax.text(y.index[-1] + .15, y.values[-1], LABEL[g], va="center", fontsize=8, color=INK)
ax.set_xlim(2017.7, 2025.9); ax.set_ylim(0, 2.2)
ax.set_ylabel("Median PPR"); ax.grid(axis="y", color=GRID, lw=.6); ax.set_axisbelow(True)
ax.legend(frameon=False, ncol=4, fontsize=8, loc="upper left")
ax.set_title("Figure 2. Median PPR by FDA approval year", loc="left", fontsize=9, color=INK)
fig.tight_layout(); fig.savefig(f"{OUT}/fig2_ppr_by_year.png"); plt.close(fig)

# Fig 3: heatmap area x group (diverging around PPR = 1, log2 scale)
cmap = LinearSegmentedColormap.from_list("div", ["#ec4647", "#efefef", "#257de0"])
H = by_area[[LABEL[g] for g in GROUPS]]
H = H.loc[H.index.drop("Other").tolist() + ["Other"]]
fig, ax = plt.subplots(figsize=(6.5, 2.9), dpi=200)
L = np.log2(H.values.astype(float).clip(0.05))
im = ax.imshow(L, cmap=cmap, norm=TwoSlopeNorm(0, -3, 3), aspect="auto")
for i in range(H.shape[0]):
    for j in range(H.shape[1]):
        v = H.values[i, j]
        ax.text(j, i, f"{v:.2f}", ha="center", va="center", fontsize=8,
                color="white" if abs(np.log2(max(v, .05))) > 1.8 else INK)
ax.set_xticks(range(H.shape[1])); ax.set_xticklabels(H.columns, color=INK)
ax.set_yticks(range(H.shape[0]))
ax.set_yticklabels([f"{a} (n={by_area.loc[a,'n_programs']})" for a in H.index], color=INK)
ax.tick_params(length=0); [s.set_visible(False) for s in ax.spines.values()]
cb = fig.colorbar(im, ax=ax, fraction=.03, pad=.02, ticks=[-3, -2, -1, 0, 1, 2, 3])
cb.ax.set_yticklabels(["0.125", "0.25", "0.5", "1", "2", "4", "8"], fontsize=7); cb.outline.set_visible(False)
cb.set_label("Median PPR (red = under, blue = over)", fontsize=7, color=INK2)
ax.set_title("Figure 3. Median PPR by therapeutic area", loc="left", fontsize=9, color=INK)
fig.tight_layout(); fig.savefig(f"{OUT}/fig3_ppr_by_area.png"); plt.close(fig)

print(pd.DataFrame(audit).to_string()); print(overall.to_string()); print(by_year.to_string())
print(trend.to_string()); print(by_area.to_string()); print(by_area_under.to_string())
print(us_tab.to_string()); print(json.dumps(res, default=str))
