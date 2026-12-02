"""Talk figure with synthetic patients: clinical category over time beside two measures of seizure dynamics."""
import numpy as np, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt, shutil
T = "/path/to/scratch/slides_v2/"
plt.rcParams.update({"font.family": "sans-serif", "font.sans-serif": ["Arial", "Liberation Sans", "DejaVu Sans"], "font.size": 10})
SF, ON, NAVY, MUTE = "#2166AC", "#B2182B", "#1B2A41", "#5B6675"
CAT = {"Not DR": ("#EEF1F5", "#333"), "DR": ("#9AA3AF", "white"), "History of DR; controlled": ("#D5DAE1", "#222"), "Seizure-free after surgery": ("#D5DAE1", "#222"), "Surgery-resistant": ("#5B6675", "white")}
END = 12
P = [dict(lab="Controlled on the first ASM;\n1 breakthrough seizure", segs=[(0, .5, "O"), (.5, 7, "S"), (7, 7.3, "O"), (7.3, 12, "S")], cats=[(0, 12, "Not DR")], ev=[(0, "ASM 1")], now="Not DR"),
     dict(lab="Remissions of 1 to 2 years,\nrepeated relapses", segs=[(0, .5, "O"), (.5, 2.3, "S"), (2.3, 3.1, "O"), (3.1, 4.9, "S"), (4.9, 5.8, "O"), (5.8, 7.4, "S"), (7.4, 8.4, "O"), (8.4, 10.6, "S"), (10.6, 11.2, "O"), (11.2, 12, "S")], cats=[(0, 12, "Not DR")], ev=[(0, "ASM 1"), (2.6, "dose"), (5.2, "dose"), (7.8, "dose")], now="Not DR"),
     dict(lab="Fails 2 ASMs, then controlled\non a third; 1 breakthrough", segs=[(0, 4.2, "O"), (4.2, 9, "S"), (9, 9.3, "O"), (9.3, 12, "S")], cats=[(0, 2.8, "Not DR"), (2.8, 5.2, "DR"), (5.2, 12, "History of DR; controlled")], ev=[(0, "ASM 1"), (1.4, "ASM 2"), (4.0, "ASM 3")], now="Not DR\n(history of DR)"),
     dict(lab="Drug-resistant; surgery;\nseizure-free, then relapse", segs=[(0, 5, "O"), (5, 9.5, "S"), (9.5, 12, "O")], cats=[(0, 2.5, "Not DR"), (2.5, 6, "DR"), (6, 9.5, "Seizure-free after surgery"), (9.5, 12, "Surgery-resistant")], ev=[(0, "ASM 1"), (1.2, "ASM 2"), (3.2, "ASM 3"), (5, "surgery")], now="DR;\nsurgery-resistant"),
     dict(lab="Drug-resistant; ongoing,\n2 brief remissions", segs=[(0, 6, "O"), (6, 6.7, "S"), (6.7, 9.6, "O"), (9.6, 10.2, "S"), (10.2, 12, "O")], cats=[(0, 2.5, "Not DR"), (2.5, 12, "DR")], ev=[(0, "ASM 1"), (1.2, "ASM 2"), (3.4, "ASM 3"), (7.4, "ASM 4")], now="DR")]
fig = plt.figure(figsize=(10.8, 3.95)); n = len(P)
ax = fig.add_axes([0.205, 0.165, 0.435, 0.765]); ax.set_xlim(0, END); ax.set_ylim(-0.55, n - 0.25); ax.set_yticks([]); ax.set_xticks(range(0, 13, 2)); ax.tick_params(labelsize=9)
for s_ in ("top", "right", "left"): ax.spines[s_].set_visible(False)
ax.set_xlabel("Years since diagnosis (synthetic patients)", fontsize=9.5, labelpad=2)
al = fig.add_axes([0.0, 0.165, 0.20, 0.765]); al.set_xlim(0, 1); al.set_ylim(-0.55, n - 0.25); al.axis("off")
am = fig.add_axes([0.655, 0.165, 0.345, 0.765]); am.set_xlim(0, 1); am.set_ylim(-0.55, n - 0.25); am.axis("off")
for x, t in ((0.0, "Category\nat year 12"), (0.33, "Time with\nongoing seizures"), (0.66, "Relapses per\nseizure-free year")): am.text(x, n - 0.33, t, fontsize=9.3, fontweight="bold", color=NAVY, va="bottom", ha="left", linespacing=1.15)
ax.text(0, n - 0.33, "Seizure course", fontsize=9.3, fontweight="bold", color=NAVY, va="bottom"); al.text(0.03, n - 0.33, "Patient", fontsize=9.3, fontweight="bold", color=NAVY, va="bottom")
for i, p in enumerate(P):
    y = n - 1 - i - 0.12
    for a, b, s_ in p["segs"]: ax.barh(y + 0.12, b - a, left=a, height=0.30, color=SF if s_ == "S" else ON, edgecolor="none")
    for a, b, c in p["cats"]:
        fc, tc = CAT[c]; ax.barh(y - 0.19, b - a, left=a, height=0.21, color=fc, edgecolor="white", lw=1.2); ax.text((a + b) / 2, y - 0.195, c, ha="center", va="center", fontsize=7.8, color=tc)
    for t, l in p["ev"]: ax.plot([t + 0.04], [y + 0.31], marker="v", color="black", ms=4.5, clip_on=False); ax.text(t + 0.16, y + 0.30, l, ha="left", va="bottom", fontsize=7.6, color="#222")
    al.text(0.03, y, p["lab"], fontsize=9.3, va="center", ha="left", linespacing=1.15)
    on = sum(b - a for a, b, s_ in p["segs"] if s_ == "O"); sf = END - on; rel = sum(1 for k in range(1, len(p["segs"])) if p["segs"][k][2] == "O" and p["segs"][k - 1][2] == "S"); fr = on / END
    am.text(0.0, y, p["now"], fontsize=9.3, va="center", ha="left", linespacing=1.1)
    am.barh(y, 0.20, left=0.33, height=0.2, color="#E6E9EE"); am.barh(y, 0.20 * fr, left=0.33, height=0.2, color=ON); am.text(0.545, y, f"{100 * fr:.0f}%", fontsize=10, va="center", ha="left", fontweight="bold")
    am.text(0.66, y, f"{rel / sf:.1f}", fontsize=10, va="center", ha="left", fontweight="bold"); am.text(0.74, y, f"({rel} in {sf:.0f} y)" if sf >= 2 else f"({rel} in {sf:.1f} y)", fontsize=7.8, va="center", ha="left", color=MUTE)
    if i < n - 1: fig.lines.append(plt.Line2D([0.01, 0.995], [0.165 + 0.765 * ((y - 0.44) + 0.55) / (n - 0.25 + 0.55)] * 2, color="#E1E5EA", lw=0.8, transform=fig.transFigure))
kx = 0.205; ky = 0.03
for col, lab, dx in ((SF, "Seizure-free", 0), (ON, "Ongoing seizures", 0.095)): fig.patches.append(plt.Rectangle((kx + dx, ky - 0.012), 0.016, 0.026, color=col, transform=fig.transFigure)); fig.text(kx + dx + 0.02, ky, lab, fontsize=8.8, va="center")
fig.text(kx + 0.23, ky, "Gray band: clinical category at that time.  DR, drug-resistant; ASM, antiseizure medication.", fontsize=8.8, va="center", color="#333")
fig.savefig(T + "s_categories_dynamics.png", dpi=220); shutil.copy(T + "s_categories_dynamics.png", "/path/to/project/outputs/figures/fig_94_categories_dynamics.png"); print("ok")
