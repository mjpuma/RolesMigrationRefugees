"""Figures for the valued migrant roles (White's REGGE). Run from the repository root after
migrant_valued_roles.R, migrant_valued_geography.R and migrant_valued_drivers.R:
    python3 analysis/migrant_valued_figures.py [output_dir]
Writes <output_dir>/undesa_valued/figures/M1_roles.png/.pdf and M2_similarity_and_change.png/.pdf"""
import json, os, sys, numpy as np, pandas as pd, matplotlib
matplotlib.use("Agg"); import matplotlib.pyplot as plt
from matplotlib.collections import PolyCollection
from matplotlib.lines import Line2D
from matplotlib.patches import Circle, Patch, FancyArrowPatch
D = os.path.join(sys.argv[1] if len(sys.argv) > 1 else "output", "undesa_valued"); O = os.path.join(D, "figures"); os.makedirs(O, exist_ok=True)
INK, MUT, GR = "#17262b", "#52656b", "#e2e6e5"; COL = {1: "#eda100", 2: "#e87ba4", 3: "#007a98", 4: "#4a3aa7"}; NAME = {1: "V1 Hubs", 2: "V2 Large and mid-size", 3: "V3 Small", 4: "V4 Very small"}
plt.rcParams.update({"font.size": 10, "axes.spines.top": False, "axes.spines.right": False, "axes.edgecolor": "#a9b3b3", "xtick.color": MUT, "ytick.color": INK, "axes.labelcolor": MUT, "text.color": INK})
rd = lambda f: pd.read_csv(os.path.join(D, f), keep_default_na=False, na_values=["NA"] if "roles_by" not in f else [])
ro = rd("roles_by_country_period.csv"); ro["role"] = pd.to_numeric(ro.role, errors="coerce"); loc = pd.read_csv("data_ref/country_location.csv", keep_default_na=False).set_index("iso3")
save = lambda f, n: [f.savefig(os.path.join(O, f"{n}.{e}"), dpi=200, facecolor="white") for e in ("png", "pdf")]
title = lambda a, l, t: a.set_title(f"{l}   {t}", loc="left", fontsize=11.5, weight="bold", color=INK)
# M1: map, flows between roles, persistence
f = plt.figure(figsize=(13, 10)); a = f.add_axes([.02, .42, .96, .52]); dom = ro.dropna(subset=["role"]).groupby("iso3").role.agg(lambda s: s.mode().max()).astype(int)
changed = ro.dropna(subset=["role"]).groupby("iso3").role.nunique(); seen = set()
for g in json.load(open("data_ref/ne_110m_admin_0_countries.geojson"))["features"]:
    i = g["properties"]["ISO_A3_EH"]; p = g["geometry"]["coordinates"]; p = [p] if g["geometry"]["type"] == "Polygon" else p
    if i == "ATA": continue
    seen.add(i); a.add_collection(PolyCollection([np.array(q[0]) for q in p], facecolor=COL[dom[i]] if i in dom.index else "#eceeed", edgecolor="white", lw=.4, hatch="////" if changed.get(i, 1) > 1 else None))
for i in dom.index:
    if i not in seen and i in loc.index: a.scatter(loc.lon[i], loc.lat[i], s=26, color=COL[dom[i]], edgecolor="white", lw=.5, zorder=4)
a.set_xlim(-180, 180); a.set_ylim(-57, 84); a.set_aspect(1.2); a.axis("off"); title(a, "A", "Most frequent role of each country, 1990 to 2020")
n = ro.groupby("role").iso3.agg(["size", "nunique"])
a.legend(handles=[Patch(color=COL[k], label=f"{NAME[k]} ({n['nunique'][k]} countries at some point)") for k in COL] + [Patch(facecolor="#dddddd", hatch="////", edgecolor="white", label="Changed role at least once")], loc="lower left", frameon=False, fontsize=9, bbox_to_anchor=(0, .02))
b = f.add_axes([.06, .05, .4, .31]); fl = rd("role_flows.csv"); fl = fl.dropna(); pos = {1: (0, 1), 2: (2.2, 1), 3: (0, 0), 4: (2.2, 0)}
for _, r in fl.iterrows():
    i, j, s = int(r["from"]), int(r["to"]), r.share
    if i == j or s < .0005: continue
    b.add_patch(FancyArrowPatch(pos[i], pos[j], connectionstyle="arc3,rad=.16", arrowstyle="-|>", mutation_scale=13, lw=.8 + 14 * s, color="#93a1a1", shrinkA=26, shrinkB=26, zorder=1))
    (x0, y0), (x1, y1) = pos[i], pos[j]; dx, dy = x1 - x0, y1 - y0; b.text((x0 + x1) / 2 + dy * .3, (y0 + y1) / 2 - dx * .115, f"{100 * s:.0f}%" if s >= .01 else f"{100 * s:.1f}%", ha="center", va="center", fontsize=9, color=INK, bbox=dict(fc="white", ec="none", pad=1), zorder=3)
for k, (x, y) in pos.items():
    w = fl[(fl["from"] == k) & (fl["to"] == k)].share.sum(); b.scatter([x], [y], s=1500, color=COL[k], zorder=2); b.text(x, y, f"V{k}", ha="center", va="center", weight="bold", color="white" if k > 2 else INK, zorder=4); b.text(x, y + (.33 if y else -.36), "within: " + (f"{100 * w:.0f}%" if w >= .01 else "<0.1%"), ha="center", fontsize=9, color=MUT)
b.set_xlim(-.5, 2.7); b.set_ylim(-.5, 1.5); b.axis("off"); title(b, "B", "Share of all migrants moving between roles")
c = f.add_axes([.6, .08, .36, .25]); t = rd("role_transitions.csv"); M = np.zeros((4, 4)); N = np.zeros((4, 4))
for _, r in t.iterrows(): M[int(r["from"]) - 1, int(r["to"]) - 1] = r.prob; N[int(r["from"]) - 1, int(r["to"]) - 1] = r.n
c.imshow(M, cmap=matplotlib.colors.LinearSegmentedColormap.from_list("b", ["#f7f9f9", "#86b6ef", "#1c5cab"]), vmin=0, vmax=1, aspect="auto")
for i in range(4):
    for j in range(4):
        if N[i, j]: c.text(j, i, f"{100 * M[i, j]:.0f}%\n(n={int(N[i, j])})", ha="center", va="center", fontsize=9, color="white" if M[i, j] > .6 else INK)
c.set_xticks(range(4), [f"V{k}" for k in COL]); c.set_yticks(range(4), [f"V{k}" for k in COL]); c.set_xlabel("Role in the next period"); c.set_ylabel("Role"); c.tick_params(length=0); [s.set_visible(False) for s in c.spines.values()]; title(c, "C", "Countries rarely change role"); save(f, "M1_roles")
# M2: neighbours, QAP, change drivers
f = plt.figure(figsize=(13, 4.9)); P = [1995, 2000, 2005, 2010, 2015, 2020]; nb = rd("geography_neighbours.csv"); a = f.add_axes([.065, .17, .2, .62])
for k, c_, l in (("most similar in REGE", "#b84a12", "Most similar country"), ("closest in size", "#1f5fa8", "Country closest in size"), ("any other country", "#8a9696", "Any two countries")):
    v = nb[nb.comparison == k].set_index("period").median_km[P] / 1000; a.plot(P, v, color=c_, lw=2, marker="o", ms=6, mec="white"); a.text(*{"most similar in REGE": (2020, 1.15), "closest in size": (2007, 5.45), "any other country": (2020, 8.35)}[k], l, ha="right", fontsize=9, color=INK)
a.set_ylim(0, 9.5); a.set_xticks([1995, 2005, 2015]); a.set_ylabel("Median distance (thousand km)"); a.set_xlabel("Period ending"); a.grid(axis="y", color=GR, lw=.8); title(a, "A", "Similar countries are near")
q = rd("geography_qap.csv"); T = [("log_distance", "Distance"), ("shared_border", "Shared border"), ("same_region", "Same region"), ("population_difference", "Population difference"), ("conflict_difference", "Conflict difference"), ("income_difference", "Income difference")]; b = f.add_axes([.415, .17, .19, .62])
for y, (k, l) in enumerate(T[::-1]):
    w = q[q.term == k]; sg = w.p_qap < .05; b.scatter(w.beta[sg], [y] * sg.sum(), s=44, color="#b84a12", edgecolor="white", zorder=3); b.scatter(w.beta[~sg], [y] * (~sg).sum(), s=36, facecolor="white", edgecolor="#b84a12", zorder=3)
b.axvline(0, color=MUT, lw=1); b.set_yticks(range(len(T)), [l for _, l in T[::-1]]); b.grid(axis="x", color=GR, lw=.8); b.set_xlabel("Effect on similarity, beyond size (SD)"); title(b, "B", "What makes countries alike"); b.legend(handles=[Line2D([], [], marker="o", ls="", mfc="#b84a12", mec="white", ms=7, label="p < 0.05"), Line2D([], [], marker="o", ls="", mfc="white", mec="#b84a12", ms=6, label="not clear")], frameon=False, fontsize=8.5, loc="lower left", bbox_to_anchor=(-.02, -.02))
r = rd("change_drivers.csv"); c = f.add_axes([.755, .17, .23, .62]); T = [("conflict_deaths", "Conflict deaths"), ("gdp_pc", "Income"), ("drought12_ext", "Drought extent*"), ("spei48_dec", "Wetter start"), ("flood_affected", "Flood"), ("storm_affected", "Storm")]
for d, (k, l) in enumerate((("log_out", "Leaving"), ("log_in", "Arriving"))):
    for y, (t_, _) in enumerate(T[::-1]):
        w = r[(r.outcome == k) & (r.term == t_)].iloc[0]; yy = y + (.17 if d == 0 else -.17); cl = ("#b84a12", "#1f5fa8")[d]; c.plot([w.pct_low, w.pct_high], [yy, yy], color=cl, lw=1.8); c.scatter(w.percent, yy, s=42, marker="os"[d], color=cl, edgecolor="white", zorder=3)
c.axvline(0, color=MUT, lw=1); c.set_yticks(range(len(T)), [l for _, l in T[::-1]]); c.grid(axis="x", color=GR, lw=.8); c.set_xlabel("Change in migrants per SD (%), 95% interval"); title(c, "C", "What goes with change"); c.legend(handles=[Line2D([], [], marker="os"[d], color=("#b84a12", "#1f5fa8")[d], mec="white", label=l) for d, l in enumerate(("Leaving", "Arriving"))], frameon=False, fontsize=9, loc="upper right", bbox_to_anchor=(1.03, .62))
f.text(.065, .025, "A, B: six five-year periods; one marker per period in B. C: within countries, country and period effects. *Drought does not hold up with country trends (change_drivers_checks.csv).", fontsize=8.5, color=MUT); save(f, "M2_similarity_and_change")
