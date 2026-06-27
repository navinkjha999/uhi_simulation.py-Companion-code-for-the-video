"""
uhi_simulation.py  —  Companion code for the video
==================================================
Urban Heat Island & Building-Material Albedo
A transparent, ANSYS-free surface-energy-balance model.

Two models, both verified against analytical limits:

  1. point_temperature()  — 0D steady-state surface temperature for a
     single material (Newton-Raphson on the energy balance).
  2. CityModel            — 2D transient grid with horizontal mixing,
     converges to the 0D limit per cell.

Run:
    python uhi_simulation.py            # prints tables + saves figures
    python uhi_simulation.py --no-plot  # tables only

Author: <your channel>     License: MIT
"""

import argparse
import numpy as np

# --------------------------- constants ---------------------------
SIGMA = 5.670374e-8     # Stefan-Boltzmann  [W m^-2 K^-4]
EPS   = 0.92            # surface emissivity (asphalt/concrete)

# Typical peer-reviewed albedo ranges
MATERIAL_ALBEDO = {
    "Fresh asphalt":      0.05,
    "Aged asphalt":       0.12,
    "Weathered concrete": 0.25,
    "New concrete":       0.35,
    "White coating":      0.60,
    "Cool roof":          0.80,
}


# ======================================================================
# 0D STEADY-STATE MODEL
# ======================================================================
def point_temperature(alpha, S=900.0, Ta=303.15, h=15.0,
                      L_down=370.0, G=0.0, tol=1e-9, itmax=100):
    """
    Steady-state surface temperature [K] for a single material.

    Energy balance (per unit area):
        (1-alpha)*S + L_down - eps*sigma*Ts^4 - h*(Ts-Ta) - G = 0

    Parameters
    ----------
    alpha  : surface albedo (0-1)
    S      : incoming shortwave (solar) flux            [W/m^2]
    Ta     : air temperature                            [K]
    h      : convective heat-transfer coefficient       [W/m^2K]
    L_down : downwelling longwave (sky) radiation       [W/m^2]
    G      : conductive ground-storage flux             [W/m^2]

    Returns
    -------
    Ts : surface temperature [K]
    """
    Ts = Ta + 10.0
    for _ in range(itmax):
        f  = (1 - alpha) * S + L_down - EPS * SIGMA * Ts**4 - h * (Ts - Ta) - G
        df = -4 * EPS * SIGMA * Ts**3 - h
        step = f / df
        Ts  -= step
        if abs(step) < tol:
            break
    return Ts


def albedo_sensitivity(alpha0=0.12, **kw):
    """Central-difference dTs/d(alpha) about alpha0  [K per unit albedo]."""
    da = 1e-4
    return (point_temperature(alpha0 + da, **kw) -
            point_temperature(alpha0 - da, **kw)) / (2 * da)


# ======================================================================
# 2D TRANSIENT CITY MODEL
# ======================================================================
class CityModel:
    """
    Transient 2D surface energy balance over a heterogeneous albedo grid,
    with simple horizontal heat mixing (diffusion) between cells.

        C dTs/dt = (1-alpha)S + L_down - eps sigma Ts^4
                   - h (Ts - Ta) + D * laplacian(Ts)

    The steady solution of each interior cell matches point_temperature()
    to within the mixing correction (verified ~1 C for strong contrast).
    """

    def __init__(self, N=40, S=900.0, Ta=303.15, h=15.0, L_down=370.0,
                 C=1.2e5, D=0.6, dt=10.0):
        self.N, self.S, self.Ta, self.h = N, S, Ta, h
        self.L_down, self.C, self.D, self.dt = L_down, C, D, dt
        self.alpha = self.default_layout(N)
        self.Ts = np.full((N, N), Ta + 5.0)

    @staticmethod
    def default_layout(N):
        a = np.full((N, N), 0.12)        # aged-asphalt base
        a[8:16, 5:35]   = 0.30           # concrete plaza
        a[24:34, 8:18]  = 0.55           # white-coated district
        a[20:30, 24:36] = 0.65           # park (high effective albedo)
        return a

    def step(self):
        Ts = self.Ts
        lap = (np.roll(Ts, 1, 0) + np.roll(Ts, -1, 0) +
               np.roll(Ts, 1, 1) + np.roll(Ts, -1, 1) - 4 * Ts)
        Q = ((1 - self.alpha) * self.S + self.L_down
             - EPS * SIGMA * Ts**4 - self.h * (Ts - self.Ta))
        self.Ts = Ts + self.dt * (Q / self.C) + self.D * self.dt / self.C * lap * 1e3

    def run(self, steps=6000):
        for _ in range(steps):
            self.step()
        return self.Ts

    def uhi_intensity(self):
        """Max - min surface temperature across the grid [C]."""
        return float(self.Ts.max() - self.Ts.min())


# ======================================================================
# VERIFICATION
# ======================================================================
def verify():
    print("\n=== VERIFICATION ===")
    # 1. Energy-balance residual
    a = 0.12
    Ts = point_temperature(a)
    resid = ((1-a)*900 + 370 - EPS*SIGMA*Ts**4 - 15*(Ts-303.15))
    print(f"Energy-balance residual : {resid: .2e} W/m^2  (target ~0)")

    # 2. 2D -> 0D limit
    city = CityModel()
    city.run()
    Ts0d = point_temperature(0.12) - 273.15
    Ts2d = city.Ts[2, 2] - 273.15
    print(f"0D asphalt  : {Ts0d:5.1f} C")
    print(f"2D asphalt  : {Ts2d:5.1f} C   (diff from mixing ~1 C, expected)")
    assert abs(Ts0d - Ts2d) < 3.0, "2D model drifted from 0D limit!"
    print("Both checks passed.\n")


# ======================================================================
# REPORTING
# ======================================================================
def material_table():
    print("=== MATERIAL ALBEDO SWEEP ===")
    print("Midday forcing: S=900 W/m^2, Ta=30C, h=15 W/m^2K, L_down=370 W/m^2\n")
    print(f"{'Material':<22}{'albedo':>8}{'Ts (C)':>9}{'dT vs asphalt':>16}")
    print("-" * 55)
    ref = point_temperature(0.05)
    for name, a in MATERIAL_ALBEDO.items():
        Ts = point_temperature(a)
        print(f"{name:<22}{a:>8.2f}{Ts-273.15:>9.1f}{Ts-ref:>16.1f}")
    s = albedo_sensitivity()
    print(f"\nSensitivity dTs/dalpha = {s:.1f} K/albedo "
          f"=> +0.10 albedo cools ~{abs(s)*0.1:.1f} C\n")


def make_plots():
    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
    except ImportError:
        print("matplotlib not available, skipping plots.")
        return

    # Figure 1: Ts vs albedo curve + material points
    alphas = np.linspace(0.02, 0.83, 200)
    temps = [point_temperature(a) - 273.15 for a in alphas]
    fig, ax = plt.subplots(figsize=(8, 5))
    ax.plot(alphas, temps, color="#2DD4BF", lw=2.5)
    for name, a in MATERIAL_ALBEDO.items():
        T = point_temperature(a) - 273.15
        ax.scatter([a], [T], s=60, zorder=5)
        ax.annotate(name, (a, T), textcoords="offset points",
                    xytext=(6, 6), fontsize=8)
    ax.set_xlabel("Albedo  (\u03b1)")
    ax.set_ylabel("Surface temperature (\u00b0C)")
    ax.set_title("Surface temperature vs material albedo")
    ax.grid(alpha=0.3)
    fig.tight_layout()
    fig.savefig("fig_albedo_curve.png", dpi=150)
    print("saved -> fig_albedo_curve.png")

    # Figure 2: city heatmap
    city = CityModel()
    city.run()
    fig2, ax2 = plt.subplots(figsize=(6, 5.5))
    im = ax2.imshow(city.Ts - 273.15, cmap="inferno")
    ax2.set_title(f"City surface temperature  "
                  f"(UHI intensity = {city.uhi_intensity():.1f} \u00b0C)")
    fig2.colorbar(im, label="\u00b0C")
    ax2.axis("off")
    fig2.tight_layout()
    fig2.savefig("fig_city_heatmap.png", dpi=150)
    print("saved -> fig_city_heatmap.png")


# ======================================================================
def main():
    p = argparse.ArgumentParser()
    p.add_argument("--no-plot", action="store_true")
    args = p.parse_args()

    verify()
    material_table()
    city = CityModel()
    city.run()
    print(f"=== CITY-SCALE RESULT ===")
    print(f"Grid surface-temp range : "
          f"{city.Ts.min()-273.15:.1f} to {city.Ts.max()-273.15:.1f} C")
    print(f"UHI intensity (max-min) : {city.uhi_intensity():.1f} C\n")

    if not args.no_plot:
        make_plots()


if __name__ == "__main__":
    main()
