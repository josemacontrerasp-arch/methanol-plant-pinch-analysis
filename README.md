# Pinch Analysis Tool

A pinch-analysis script for heat-exchanger network design and diagnosis.
Give it lists of hot and cold streams (each with supply temperature, target
temperature, and duty), pick a ΔT_min, and get the pinch temperature, the
minimum hot and cold utility targets, composite curves, the grand composite
curve, and a comparison of the current heat-exchanger network against the
thermodynamic targets.

The implementation is the standard shifted-temperature problem-table /
cascade algorithm (Linnhoff & Hindmarsh, 1983).

## Inputs / outputs

| | |
|---|---|
| **In** | A `hot_streams` list and a `cold_streams` list, each containing tuples of `(name, T_supply, T_target, Q)` in °C, °C, MW. The current HEN (process-process recovery + utility duties on each unit) supplied separately for the current-vs-target comparison. ΔT_min in °C. |
| **Out (console)** | Pinch temperature (hot / cold sides); minimum hot utility `Q_H,min`; minimum cold utility `Q_C,min`; the current HEN's hot and cold utility duties; process-process recovery; excess utility on each side; percentage of the achievable thermodynamic recovery that the current design already captures. |
| **Out (figures)** | `figures/composite_curves.{pdf,png}` — hot and cold composite curves with ΔT_min envelope; `figures/grand_composite.{pdf,png}` — net heat flow vs shifted temperature, pinch marked; `figures/hen_vs_targets.{pdf,png}` — current design vs pinch targets, hot/cold side. |

To analyse a different flowsheet, just edit the `hot_streams` and
`cold_streams` lists at the top of the script.

## How the script works

1. Builds the shifted-temperature intervals: hot stream supply/target shifted
   by `-ΔT_min/2`, cold by `+ΔT_min/2`.
2. Sums the CP (heat-capacity flow rate, MW/°C) of all streams active in each
   interval; the net heat surplus per interval is `(ΣCP_hot − ΣCP_cold) · ΔT`.
3. Runs the cumulative heat cascade and pushes its most-negative value to
   zero — that offset is the minimum hot utility. The end of the cascade is
   the minimum cold utility. The pinch is the interval boundary where the
   feasible cascade reaches zero.
4. Builds composite curves by summing CP per interval and integrating.
5. Compares the targets to the actual HEN (supplied as separate constants).

Segments with a phase change are handled as single segments with an
effective `CP = Q / |ΔT|` (the implementation uses `CP = Q / 0.1` for purely
isothermal segments, giving them effectively unlimited CP for the cascade —
verify this if you bring tightly isothermal streams of your own).

## How to run

```bash
pip install -r requirements.txt
python pinch_analysis.py
```

On Windows, set `PYTHONIOENCODING=utf-8` first (PowerShell:
`$env:PYTHONIOENCODING="utf-8"`; cmd: `set PYTHONIOENCODING=utf-8`) — the
script prints `ΔT`, `CO₂`, and other Unicode characters which the default
`cp1252` console encoding cannot handle.

## Demo case (what ships with this repo)

The bundled stream table comes from an Aspen Plus V14 simulation of a
CO₂-to-methanol flowsheet (MEA capture + synthesis loop with recycle +
distillation + integrated heat exchangers). 10 hot streams and 8 cold
streams are inlined:

- **Hot streams:** reactor effluent across EX1/EX3/B14, lean-MEA across
  EX2/EX4, CO₂-wet vapour from the stripper overhead (EX5), column bottoms
  (EX6), reactor exotherm (isothermal at 230 °C), distillation condenser
  (isothermal at 31.3 °C), CO₂ dryer trim.
- **Cold streams:** reactor feed across EX1 + HEAT1 trim, rich-MEA across
  EX2/EX3/HEAT2, CO₂ reheat (EX6 cold side), stripper reboiler (≈125 °C),
  column reboiler (≈106 °C).
- **Current HEN process–process recovery:** 66.5 MW across six cross-exchangers.

Running with ΔT_min = 10 °C produces:

| | Value |
|---|---|
| Pinch temperature (hot / cold) | 62.9 / 52.9 °C |
| Minimum hot utility `Q_H,min` | 50.0 MW |
| Minimum cold utility `Q_C,min` | 36.6 MW |
| Current hot utility (incl. trim heater) | 90.8 MW |
| Current cold utility | 64.2 MW |
| Current process–process recovery | 66.5 MW |
| Current `Q_H` / `Q_H,min` | 181.5 % |
| Thermodynamic recovery captured | 62.0 % |

Reading: the current HEN already captures 62 % of the achievable
process-process recovery; about 40.8 MW of hot-utility duty and 27.6 MW of
cold-utility duty are above the ΔT_min = 10 °C target. Those numbers set the
upper bound on what HEN-retrofit work could save before changing the
flowsheet.

## Limitations / scope

- **No utility cascade** — only the pinch targets and the current vs target
  comparison are computed. Steam-level selection / utility temperature
  intervals are not modelled.
- **No HEN synthesis** — the script does not propose a new exchanger network
  topology; it only quantifies the thermodynamic headroom.
- **Single ΔT_min case at a time** — sensitivity to ΔT_min is not built in;
  rerun the script with a different value if needed.
- **Phase-change segments** are lumped as single intervals with an effective
  CP. For tightly isothermal streams this needs review.

## Attribution

- **Method:** Linnhoff, B. & Hindmarsh, E. (1983). *The pinch design method
  for heat exchanger networks.* Chemical Engineering Science 38, 745–763.
  General treatment per Smith, R., *Chemical Process Design and Integration*,
  2nd ed., Wiley, 2016.
- **Demo data:** stream table derived from an Aspen Plus V14 simulation of a
  CO₂-to-methanol process (capture + synthesis loop + distillation).

## License

MIT — see [LICENSE](LICENSE).
