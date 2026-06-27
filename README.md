# Urban Heat Island & Building-Material Albedo

A transparent, **ANSYS-free** surface-energy-balance model that shows how
building-material albedo controls urban surface temperatures — and how a
city heats up block by block.

Companion code for the video *"Why Your City Traps Heat — The Albedo Math."*

![city heatmap](fig_city_heatmap.png)

## What's inside

| File | Purpose |
|------|---------|
| `uhi_simulation.py` | Standalone model: 0D point solver + 2D `CityModel`, with verification, tables, and figures. **Start here.** |
| `uhi_albedo.py` | Manim animation (5 scenes) for the video. |
| `uhi_common.py` | Shared Manim helpers: palette, glow, narration, physics. |
| `make_thumbnail.py` | Pillow thumbnail generator. |

## The physics

Every surface obeys a steady-state energy balance:

```
(1 − α)·S  +  L↓  −  ε·σ·Ts⁴  −  h·(Ts − Ta)  =  0
```

- `(1 − α)·S` — absorbed shortwave (solar). **Albedo lives here.**
- `L↓` — downwelling longwave (sky) radiation
- `ε·σ·Ts⁴` — longwave radiated away (Stefan–Boltzmann)
- `h·(Ts − Ta)` — convective loss to the air

Solved by Newton–Raphson. The 2D `CityModel` adds horizontal mixing and
converges to this 0D limit (verified to ~1 °C, the mixing correction).

## Quick start

```bash
pip install numpy matplotlib
python uhi_simulation.py          # tables + fig_albedo_curve.png + fig_city_heatmap.png
python uhi_simulation.py --no-plot
```

Example output:

```
=== VERIFICATION ===
Energy-balance residual :  3.98e-13 W/m^2  (target ~0)
0D asphalt  :  63.0 C
2D asphalt  :  62.0 C   (diff from mixing ~1 C, expected)
Both checks passed.
```

## Rendering the animation

```bash
# Windows, Python 3.11
py -3.11 -m manim -pqh uhi_albedo.py Scene1_Hook --no_latex_cleanup
# ...Scene2_EnergyBalance, Scene3_AlbedoLever, Scene4_MaterialSweep, Scene5_CityReveal
```

Requires `manim`, `edge-tts`, and a LaTeX install (MiKTeX) for the equation scene.

## Scope & honesty

This model **isolates albedo** by holding air temperature, sky radiation,
and convection fixed. A complete UHI model would also include
evapotranspiration, anthropogenic heat flux, and sky-view factor — the
issues template is open if you'd like to add them.
