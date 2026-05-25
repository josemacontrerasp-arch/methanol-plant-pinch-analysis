# Pinch Analysis — CO₂-to-Methanol Plant

A pinch analysis of the heat-exchanger network for an industrial
CO₂-to-methanol plant (CO₂ captured from cement flue gas + green H₂ from PEM
electrolysis, ≈213,000 t/yr MeOH). The script implements the standard
shifted-temperature algorithm at ΔT_min = 10 °C and compares the
thermodynamic minimum utility targets against the current heat-exchanger
network (HEN) designed in Aspen Plus.

The work was developed as part of the EURECHA 2026 Process Design Contest
entry; this repository extracts the standalone pinch step.

## What the script does

- Builds the shifted-temperature intervals from 10 hot streams and 8 cold
  streams (all defined inline as `(name, T_supply, T_target, Q)` tuples
  derived from the converged Aspen Plus flowsheet).
- Runs the heat cascade to find the **minimum hot utility** `Q_H,min`,
  **minimum cold utility** `Q_C,min`, and the **pinch temperature**.
- Builds the **hot and cold composite curves** and the **grand composite
  curve** for visual diagnosis.
- Compares the thermodynamic targets to the **current HEN** (process-process
  recovery + actual utility duties on each unit) and reports the gap.

## How to run

```bash
pip install -r requirements.txt
python pinch_analysis.py
```

On Windows, set `PYTHONIOENCODING=utf-8` first (PowerShell:
`$env:PYTHONIOENCODING="utf-8"`; cmd: `set PYTHONIOENCODING=utf-8`) — the
script prints `ΔT`, `CO₂`, and other Unicode characters which the default
`cp1252` console encoding cannot handle.

The script prints a console summary (pinch temperature, Q_H,min, Q_C,min,
current utilities, process-process recovery, excess utility, thermodynamic
recovery captured as a percentage) and writes three plots to `figures/`:

- `composite_curves.{pdf,png}` — hot vs cold composite curves with ΔT_min envelope
- `grand_composite.{pdf,png}` — net heat flow vs shifted temperature, pinch marked
- `hen_vs_targets.{pdf,png}` — current design vs pinch targets, hot/cold side

## Streams and data

All stream definitions are inline in `pinch_analysis.py`:

- **Hot streams (10):** reactor effluent across EX1/EX3/B14, lean-MEA across
  EX2/EX4, CO₂-wet vapour from the stripper overhead (EX5), column bottoms
  (EX6), reactor exotherm (isothermal at 230 °C), distillation condenser
  (isothermal at 31.3 °C), CO₂ dryer trim.
- **Cold streams (8):** reactor feed across EX1 + HEAT1, rich-MEA across
  EX2/EX3/HEAT2, CO₂ reheat (EX6 cold side), stripper reboiler (≈125 °C),
  column reboiler (≈106 °C).
- **Process-process recovery in the current design:** ≈66.5 MW across the six
  cross-exchangers (EX1+EX2+EX3+EX5+EX6).

The duties come from the converged Aspen Plus V14 simulation of the EURECHA
flowsheet; the corresponding stream temperatures, flowrates, and heat-capacity
flowrates were used to build the `(T_in, T_out, Q)` segment list. Segments
with a phase change are kept as single segments with an effective CP =
Q / |ΔT|.

## Numbers the script reports (current dataset)

For the inlined stream table at ΔT_min = 10 °C the script computes:

| | Value |
|---|---|
| Pinch temperature (hot / cold) | 62.9 / 52.9 °C |
| Minimum hot utility `Q_H,min` | 50.0 MW |
| Minimum cold utility `Q_C,min` | 36.6 MW |
| Current hot utility (incl. HEAT2) | 90.8 MW |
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
  comparison are computed. Steam-level / hot-oil selection is not modelled.
- **No HEN synthesis** — the script does not propose a new exchanger network
  topology; it only quantifies the thermodynamic headroom.
- **Stream data is frozen to one Aspen base case** — re-running for a
  different operating point requires re-deriving the stream table.
- ΔT_min = 10 °C is the only case shown; sensitivity to ΔT_min is not in
  this script.

## Attribution

- **Method:** Linnhoff & Hindmarsh problem-table / cascade algorithm
  (`Chemical Engineering Science` 1983) and the standard pinch-analysis
  textbook treatment (Smith, R., *Chemical Process Design and Integration*,
  2nd ed., Wiley, 2016).
- **Stream data:** derived from Aspen Plus V14 simulation of the EURECHA
  CO₂-to-methanol flowsheet (capture + synthesis loop + distillation).

## License

MIT — see [LICENSE](LICENSE).
