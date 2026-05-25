#!/usr/bin/env python3
"""
Pinch Analysis for CO2-to-Methanol Plant
Performs rigorous pinch analysis at ΔT_min = 10 °C using stream data from
the Aspen Plus V14 simulation (EURECHAEXCELFLOWSHEET.xlsx).

Stream data sources
Temperatures : Sheet1 of the Excel file, row 10 (Temperature, °C).
               Column letters map to stream names in row 1.
Duties       : Energy-balance table
Heat-capacity flow rates (CP, MW/°C) are calculated as Q / |ΔT| for each
stream segment.  Segments with phase change (e.g. CO2WET condensation) are
kept as single segments with an effective CP.

"""

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import MultipleLocator
import os



hot_streams = [
    # Reactor effluent cooling  (S13 → S31 → S7 → S23)
    ("Reactor effluent  (EX1 hot)",   230.0, 134.7, 26.42),
    ("Reactor effluent  (EX3 hot)",   134.7, 104.8,  9.37),
    ("Reactor effluent  (B14 cool)",  104.8,  40.0, 13.02),
    # Lean MEA cooling  (S24 → S3 → S30)
    ("Lean MEA  (EX2 hot)",          125.9,  91.9, 16.93),
    ("Lean MEA  (EX4 cool)",          91.9,  40.0, 13.19),
    # CO2-wet vapour from stripper overhead  (CO2WET → S15)
    ("CO₂WET vapour  (EX5 hot)",     114.9,  35.0, 13.14),
    # Column bottoms  (BOTTOMS → S22)
    ("Column bottoms  (EX6 hot)",     105.7,  87.5,  0.60),
    # Reactor exotherm – isothermal heat source at 230 °C
    ("Reactor exotherm (230 °C)",     230.0, 229.9, 14.65),
    # Distillation condenser – isothermal at 31.3 °C
    ("Column condenser (31 °C)",       31.3,  31.2, 22.72),
    # CO2 dryer / deep-cooling duty
    ("CO₂ dryer  (30→0 °C)",          30.0,   0.0,  0.63),
]

# 
cold_streams = [
    # Reactor-feed preheat  (S6 → S12 → S8)
    ("Reactor feed  (EX1 cold)",       52.9, 200.0, 26.42),
    ("Reactor feed  (HEAT1)",         200.0, 230.0,  3.50),
    # Rich-MEA preheat  (S16 → S2 → S9 → S17)
    ("Rich MEA  (EX2 cold)",           50.7,  81.9, 16.93),
    ("Rich MEA  (EX3 cold)",           81.9,  94.8,  9.37),
    ("Rich MEA  (HEAT2 preheater)",    94.8, 120.0, 13.14),
    # CO2 reheat  (S20 → S21)
    ("CO₂ reheat  (EX6 cold)",        -1.1,  40.0,  0.60),
    # Stripper reboiler – isothermal at ≈125 °C
    ("Stripper reboiler (125 °C)",    125.0, 125.1, 50.00),
    # Distillation reboiler – isothermal at ≈106 °C
    ("Column reboiler (106 °C)",      106.0, 106.1, 24.16),
]

DT_MIN = 10.0  # °C – minimum approach temperature

# 2.  HELPER:  compute CP (MW/°C) for each stream segment
def stream_cp(Tin, Tout, Q):
    dT = abs(Tout - Tin)
    return Q / dT if dT > 1e-6 else Q / 0.1  # isothermal → huge CP


#   BUILD SHIFTED-TEMPERATURE INTERVALS  and  HEAT CASCADE
def pinch_analysis(hot, cold, dTmin):
    
    # Collect all boundary temperatures
    #   Hot streams:  T_shifted = T_actual - dTmin/2
    #   Cold streams: T_shifted = T_actual + dTmin/2
    temps = set()
    h_segs = []
    for name, Ts, Tt, Q in hot:
        cp = stream_cp(Ts, Tt, Q)
        Ts_sh = Ts - dTmin / 2
        Tt_sh = Tt - dTmin / 2
        h_segs.append((min(Ts_sh, Tt_sh), max(Ts_sh, Tt_sh), cp))
        temps.add(Ts_sh); temps.add(Tt_sh)

    c_segs = []
    for name, Ts, Tt, Q in cold:
        cp = stream_cp(Ts, Tt, Q)
        Ts_sh = Ts + dTmin / 2
        Tt_sh = Tt + dTmin / 2
        c_segs.append((min(Ts_sh, Tt_sh), max(Ts_sh, Tt_sh), cp))
        temps.add(Ts_sh); temps.add(Tt_sh)

    temps = sorted(temps, reverse=True)  # highest first

    # 
    n = len(temps)
    surplus = np.zeros(n - 1)
    for i in range(n - 1):
        T_hi = temps[i]
        T_lo = temps[i + 1]
        dT = T_hi - T_lo
        cp_hot  = sum(cp for (lo, hi, cp) in h_segs if lo < T_hi - 1e-9 and hi > T_lo + 1e-9)
        cp_cold = sum(cp for (lo, hi, cp) in c_segs if lo < T_hi - 1e-9 and hi > T_lo + 1e-9)
        surplus[i] = (cp_hot - cp_cold) * dT   # MW  (positive = heat available)

    # initial cascade 
    cascade_Q = np.zeros(n)
    for i in range(n - 1):
        cascade_Q[i + 1] = cascade_Q[i] + surplus[i]

    # QH_min = amount to push the most negative value to zero
    QH_min = -min(cascade_Q)
    cascade_Q += QH_min          # feasible cascade
    QC_min = cascade_Q[-1]

    # Pinch is where cascade = 0
    pinch_idx = np.argmin(np.abs(cascade_Q))
    pinch_shifted = temps[pinch_idx]
    pinch_hot  = pinch_shifted + dTmin / 2
    pinch_cold = pinch_shifted - dTmin / 2

    #COMPOSITE CURVES
    def build_composite(streams, is_hot, dTmin):
        """Return (Q_cumul, T) arrays for the composite curve."""
        # Collect all actual boundary temperatures
        all_T = set()
        segs = []
        for name, Ts, Tt, Q in streams:
            cp = stream_cp(Ts, Tt, Q)
            lo, hi = (min(Ts, Tt), max(Ts, Tt))
            segs.append((lo, hi, cp))
            all_T.add(lo); all_T.add(hi)
        all_T = sorted(all_T)

        # Sum CP in each interval
        T_pts = [all_T[0]]
        Q_pts = [0.0]
        cumQ = 0.0
        for i in range(len(all_T) - 1):
            T_lo = all_T[i]
            T_hi = all_T[i + 1]
            dT_int = T_hi - T_lo
            cp_sum = sum(cp for (lo, hi, cp) in segs if lo < T_hi - 1e-9 and hi > T_lo + 1e-9)
            cumQ += cp_sum * dT_int
            T_pts.append(T_hi)
            Q_pts.append(cumQ)
        return np.array(Q_pts), np.array(T_pts)

    Qh, Th = build_composite(hot, True, dTmin)
    Qc, Tc = build_composite(cold, False, dTmin)

    # Shift composites so hot starts at QC_min and cold starts at 0
    # Convention: Cold composite sits at Q = 0 .. Qc_total
    #             Hot composite shifted right by QC_min
    Qh_plot = Qh + QC_min
    Qc_plot = Qc.copy()

    # Grand composite curve  (shifted T vs net heat flow)
    gcc_T = np.array(temps)
    gcc_Q = cascade_Q.copy()

    return (pinch_hot, pinch_cold, QH_min, QC_min,
            (Qh_plot, Th), (Qc_plot, Tc), (gcc_Q, gcc_T),
            (temps, cascade_Q))


#   RUN THE ANALYSIS
(pinch_hot, pinch_cold, QH_min, QC_min,
 (Qh, Th), (Qc, Tc), (gcc_Q, gcc_T),
 (cascade_T, cascade_heat)) = pinch_analysis(hot_streams, cold_streams, DT_MIN)

# CURRENT DESIGN COMPARISON
# From LaTeX Table – stated external utilities
QH_current_stated = 77.66   # MW  (HEAT1 3.5 + Stripper 50.0 + Column reb 24.16)
# HEAT2 (rich-MEA preheater, 94.8→120 °C) adds 13.14 MW not listed by user
QH_current_total  = QH_current_stated + 13.14   # = 90.80 MW
QC_current        = 64.21   # MW  (METREACT 14.65 + Cond 22.72 + EX4 13.19
                             #      + B14 13.02 + dryer 0.63)
# Process–process recovery
Q_recovery = 66.46  # MW  (EX1 26.42 + EX2 16.93 + EX3 9.37 + EX5 13.14 + EX6 0.60)

# Thermodynamic savings potential
savings_H = QH_current_total - QH_min   # MW that could be saved on heating
savings_C = QC_current - QC_min         # MW that could be saved on cooling
max_possible_saving_H = QH_current_total - (QH_current_total - QC_current)  # = QC_current
# A better metric: how close is current HEN to thermodynamic ideal?
# The maximum additional recovery = min(savings_H, savings_C)
# % of target achieved = (QH_target / QH_actual) * 100  where QH_target = QH_min
pct_of_target_H = (QH_min / QH_current_total) * 100 if QH_current_total > 0 else 0
excess_H = QH_current_total - QH_min
excess_C = QC_current - QC_min

# 6.  PRINT SUMMARY
print("  PINCH ANALYSIS SUMMARY  –  CO₂-to-Methanol Plant")
print(f"  ΔT_min                       = {DT_MIN:.0f} °C")
print(f"  Pinch temperature (hot/cold) = {pinch_hot:.1f} / {pinch_cold:.1f} °C")
print(f"  Minimum hot utility  QH,min  = {QH_min:.2f} MW")
print(f"  Minimum cold utility QC,min  = {QC_min:.2f} MW")
print(f"  Current hot utility  (stated)= {QH_current_stated:.2f} MW")
print(f"  Current hot utility  (incl. HEAT2) = {QH_current_total:.2f} MW")
print(f"  Current cold utility         = {QC_current:.2f} MW")
print(f"  Process–process recovery     = {Q_recovery:.2f} MW")
print(f"  Excess hot utility           = {excess_H:.2f} MW  ({excess_H/QH_current_total*100:.1f}%)")
print(f"  Excess cold utility          = {excess_C:.2f} MW  ({excess_C/QC_current*100:.1f}% )")
print(f"  Current QH / QH,min          = {QH_current_total/QH_min*100:.1f}%")
pct_captured = Q_recovery / (Q_recovery + excess_H) * 100 if (Q_recovery + excess_H) > 0 else 100
print(f"  Thermodynamic recovery captured = {pct_captured:.1f}%")
print(f"     (current recovery {Q_recovery:.1f} MW out of maximum")
print(f"      possible {Q_recovery + excess_H:.1f} MW)")


FIGDIR = os.path.join(os.path.dirname(os.path.abspath(__file__)), "figures")
os.makedirs(FIGDIR, exist_ok=True)

# Shared style
plt.rcParams.update({
    "font.family": "serif",
    "font.size": 10,
    "axes.labelsize": 11,
    "axes.titlesize": 12,
    "legend.fontsize": 9,
    "xtick.labelsize": 9,
    "ytick.labelsize": 9,
    "figure.dpi": 300,
    "savefig.dpi": 300,
    "savefig.bbox": "tight",
    "lines.linewidth": 1.5,
})

# Colours
RED = "#C0392B"
BLUE = "#2471A3"
GREY = "#7F8C8D"
GREEN = "#27AE60"
ORANGE = "#E67E22"

# Figure 1: Composite Curves
fig1, ax1 = plt.subplots(figsize=(6, 4.2))
ax1.plot(Qh, Th, color=RED,  label="Hot composite", zorder=3)
ax1.plot(Qc, Tc, color=BLUE, label="Cold composite", zorder=3)
# Shade between
ax1.fill_betweenx([min(Th.min(), Tc.min()) - 5, max(Th.max(), Tc.max()) + 5],
                   0, 0, alpha=0)  # dummy
# Mark pinch
# Find Q at pinch on each composite
pinch_Q_hot = np.interp(pinch_hot, Th, Qh) if pinch_hot <= Th.max() else Qh[-1]
# Annotate QH,min and QC,min
ax1.annotate(f"$Q_{{\\rm H,min}}$ = {QH_min:.1f} MW",
             xy=(Qc[-1] + (Qh[-1] - Qc[-1]) / 2, Tc[-1] + 15),
             fontsize=9, ha="center", color=RED,
             bbox=dict(boxstyle="round,pad=0.2", fc="white", ec=RED, alpha=0.8))
ax1.annotate(f"$Q_{{\\rm C,min}}$ = {QC_min:.1f} MW",
             xy=(QC_min / 2, Th[0] - 15),
             fontsize=9, ha="center", color=BLUE,
             bbox=dict(boxstyle="round,pad=0.2", fc="white", ec=BLUE, alpha=0.8))
# Pinch point marker
ax1.axhline(pinch_hot, ls=":", lw=0.8, color=GREY, zorder=1)
ax1.axhline(pinch_cold, ls=":", lw=0.8, color=GREY, zorder=1)
ax1.text(max(Qh[-1], Qc[-1]) * 0.02, pinch_hot + 2,
         f"Pinch {pinch_hot:.0f}/{pinch_cold:.0f} °C",
         fontsize=8, color=GREY)

ax1.set_xlabel("Cumulative enthalpy, $Q$ (MW)")
ax1.set_ylabel("Temperature (°C)")
ax1.set_title("Hot and Cold Composite Curves")
ax1.legend(loc="upper left", frameon=True, fancybox=False, edgecolor="black")
ax1.set_xlim(left=0)
ax1.grid(True, alpha=0.3)
fig1.tight_layout()
fig1.savefig(os.path.join(FIGDIR, "composite_curves.pdf"))
fig1.savefig(os.path.join(FIGDIR, "composite_curves.png"))
print(f"\n  → Saved {FIGDIR}/composite_curves.pdf")

# Figure 2: Grand Composite Curve
fig2, ax2 = plt.subplots(figsize=(5, 4.2))
ax2.plot(gcc_Q, gcc_T, color=GREEN, linewidth=2, zorder=3)
ax2.fill_betweenx(gcc_T, 0, gcc_Q, alpha=0.10, color=GREEN)
# Mark pinch (where Q ≈ 0)
pinch_idx = np.argmin(np.abs(gcc_Q))
ax2.plot(gcc_Q[pinch_idx], gcc_T[pinch_idx], "ko", ms=6, zorder=4)
ax2.annotate(f"Pinch\n{gcc_T[pinch_idx] + DT_MIN/2:.0f}/{gcc_T[pinch_idx] - DT_MIN/2:.0f} °C",
             xy=(gcc_Q[pinch_idx], gcc_T[pinch_idx]),
             xytext=(gcc_Q.max() * 0.35, gcc_T[pinch_idx]),
             fontsize=9, arrowprops=dict(arrowstyle="->", color="black"),
             bbox=dict(boxstyle="round,pad=0.2", fc="white", ec="black", alpha=0.8))
ax2.axhline(gcc_T[pinch_idx], ls=":", lw=0.8, color=GREY)
ax2.set_xlabel("Net heat flow, $Q$ (MW)")
ax2.set_ylabel("Shifted temperature (°C)")
ax2.set_title("Grand Composite Curve")
ax2.set_xlim(left=0)
ax2.grid(True, alpha=0.3)
fig2.tight_layout()
fig2.savefig(os.path.join(FIGDIR, "grand_composite.pdf"))
fig2.savefig(os.path.join(FIGDIR, "grand_composite.png"))
print(f"  → Saved {FIGDIR}/grand_composite.pdf")

# Figure 3: Current HEN vs Thermodynamic Targets
fig3, ax3 = plt.subplots(figsize=(6, 4))
x = np.arange(2)
width = 0.32
bars_current = [QH_current_total, QC_current]
bars_target  = [QH_min, QC_min]
bars_saving  = [excess_H, excess_C]

b1 = ax3.bar(x - width/2, bars_current, width, label="Current design",
             color=[RED, BLUE], alpha=0.75, edgecolor="black", linewidth=0.6)
b2 = ax3.bar(x + width/2, bars_target,  width, label="Pinch target ($\\Delta T_{\\min}$=10 °C)",
             color=[RED, BLUE], alpha=0.35, edgecolor="black", linewidth=0.6,
             hatch="//")

# Add value labels
for bar, val in zip(b1, bars_current):
    ax3.text(bar.get_x() + bar.get_width()/2, bar.get_height() + 1,
             f"{val:.1f}", ha="center", va="bottom", fontsize=9, fontweight="bold")
for bar, val in zip(b2, bars_target):
    ax3.text(bar.get_x() + bar.get_width()/2, bar.get_height() + 1,
             f"{val:.1f}", ha="center", va="bottom", fontsize=9)


for i, sav in enumerate(bars_saving):
    if sav > 0:
        mid_y = (bars_target[i] + bars_current[i]) / 2
        ax3.annotate(f"−{sav:.1f} MW\npotential",
                     xy=(x[i] - width/2, mid_y),
                     xytext=(x[i] + width + 0.22, mid_y),
                     fontsize=8, ha="left", va="center", color=ORANGE,
                     arrowprops=dict(arrowstyle="->", color=ORANGE))

ax3.set_xticks(x)
ax3.set_xticklabels(["Hot utility\n$Q_{\\rm H}$", "Cold utility\n$Q_{\\rm C}$"])
ax3.set_ylabel("Duty (MW)")
ax3.set_title("Current HEN Performance vs Pinch Targets")
ax3.legend(loc="upper right", frameon=True, fancybox=False, edgecolor="black")
ax3.set_ylim(0, max(bars_current) * 1.25)
ax3.grid(axis="y", alpha=0.3)
fig3.tight_layout()
fig3.savefig(os.path.join(FIGDIR, "hen_vs_targets.pdf"))
fig3.savefig(os.path.join(FIGDIR, "hen_vs_targets.png"))
print(f"  → Saved {FIGDIR}/hen_vs_targets.pdf")

plt.close("all")
print("\nDone.")
