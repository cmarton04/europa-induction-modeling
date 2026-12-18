# europa-induction-modeling

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.23606184.svg)](https://doi.org/10.5281/zenodo.23606184)

Modeling Europa's time-dependent magnetic induction response and subsurface ocean characterization — NASA ICONS Internship 2026

---

# About This Project

Jupiter's magnetosphere acts as a natural laboratory for probing the interior of Europa.
The tilt of Jupiter's magnetic field relative to its rotation axis causes the magnetic equator
to sweep up and down across Europa's orbital path, creating a time-varying magnetic wave.
This wave drives electric currents in Europa's subsurface ocean, producing a measurable
magnetic induction response: a signal that carries information about the ocean's
depth, thickness, and conductivity.

The goal of this project is to build a physics-based model of that induction signal and
use it to better characterize Europa's subsurface ocean.

## Method

The model implements the analytical induction framework of Zimmer et al. (2000): an
elliptically polarized primary field from Jupiter, written in complex phasor notation,
drives a secondary (induced) field in Europa's ocean. The induced field behaves like the
response of a perfect conductor, scaled down by an amplitude factor and delayed by a phase lag.


The model is flown along the real trajectories of the Galileo E4, E14, E19, and E26 flybys
and compared with the measured magnetometer data (residuals = model − measured). A
parameter-sensitivity test checks how the predicted Bx and By change under three extreme
interior scenarios, given as (conductivity S/m, ocean km, ice km): weak induction
(0.001, 150, 29), thick ice with a deep ocean (2.75, 1000, 300), and a minimal ocean shell
(2.75, 15, 29). Legend: `parameter_testing_legend.png`.

---

# Key Results (v2)

- **Numerical validation.** The induction response (amplitude A, phase lag φ) was checked
  against 60-digit arithmetic and an independent time-domain solution of the diffusion
  equation. For the default ocean (2.75 S/m, 150 km ocean, 29 km ice), A = 0.8896 and
  φ = 0.060 rad.

- **E4: the induced field matches Bx and By near closest approach.** Inside 3 Europa
  radii (~25 min), adding the modeled induced field reduces the RMS misfit of Bx and By
  from 22.4 nT (primary field only) to 12.1 nT. The ocean parameters are not fitted to
  these points. This is consistent with an induction response, but plasma effects can
  also produce Bx/By signals, so it does not by itself prove an ocean.

- **E4: Bz and |B| are not improved.** The model holds Bz fixed at -410 nT, and the
  measured Bz is already off by about -20 nT (inbound) and +10 nT (outbound) far from
  Europa. As a result, the |B| score (E4, MAPE, 120 sampled frames) is 2.59 % with no
  ocean and 2.94 % with the ocean model; it mostly measures the fixed Bz, not the ocean.
  Zimmer et al. (2000) report the same pattern for E4.

- **All four flybys (v2, |B| scores).** Same default ocean, 120 sampled frames per flyby:

  | Flyby | MAPE | NRMSE | RMSE |
  |-------|------|-------|------|
  | E4  | 2.94 % | 25.08 % | 15.63 nT |
  | E14 | 3.51 % | 31.00 % | 17.27 nT |
  | E19 | 6.61 % | 86.51 % | 31.48 nT |
  | E26 | 6.66 % | 30.30 % | 34.42 nT |

  These scores mostly reflect Bz, which the model holds fixed at -410 nT while the measured
  Bz differs from it by roughly 10-70 nT on every flyby, so they are not a measure of the
  induction model itself. E19's NRMSE is large mainly because the measured |B| varies by only
  about 36 nT during that flyby.

- **Bx and By (visual comparison, not fitted).** E14: the model reproduces the perturbation
  near closest approach in sign, timing and most of the amplitude. E26: sign and timing are
  reproduced, but the post-closest-approach Bx peak is strongly underestimated. E19: the model
  captures only a small fraction of the measured perturbation;
  Zimmer et al. (2000) found that E19 (like E11, E12, E15 and E17) agrees poorly with
  induced-dipole models, probably because of plasma currents, and analyzed only E4 and E14.

- **Parameter sensitivity.** The response amplitude is A = 0.01 (weak induction), 0.49
  (thick ice, deep ocean) and 0.91 (15 km ocean), versus 0.89 for the default. The model
  is nearly insensitive to ocean thickness (15 vs 150 km). Relative-error plots are not
  meaningful where the measured component is near zero (e.g. E14 Bx); use the residual plots.

## Limitations and Next Steps

Single-frequency analytical model, no plasma currents, Bz of the primary field is
fixed rather than fitted, the 120-frame score includes far-field points used to fit
the primary field. E19 is poorly explained by induction alone in this model; Zimmer et al. (2000)
attribute such flybys probably to plasma currents (the spacecraft was about 1 Europa radius or more
off the equatorial plane), which this model does not include.
Results from v1 (before the v2 fixes) should not be reused.

---

# Getting Started

**Requirements:** MATLAB R2026a (MATLAB Online also works).

**To run:**
1. Clone this repository.
2. In MATLAB, set the repository folder as the current folder.
3. Open `matlab/main proj/europa_flyby_model.mlx` (the main model).
4. Select flyby id or use custom file
5. Click **Run**.

The visualization scripts in `secondary field codes/` and `total field codes/` are run the
same way. Pre-rendered outputs are in `figures/main proj/`. Plain `.m` versions of the
main project code are in `matlab/main proj/.m files/`.

---

# Repository Structure

```
europa-induction-modeling/
├── figures/                                      ← Output plots and visualizations
│   ├── main proj/
│   │   ├── flyby figures/                        ← Model outputs for Galileo flybys E4, E14, E19, E26
│   │   │   ├── E4/ E14/ E19/ E26/                ← One folder per flyby, each containing:
│   │   │   │     <flyby>_field_graphs.png        ← Stackplot of measured field with model prediction overlaid
│   │   │   │     <flyby>_flyby_geometry.mp4      ← Flyby trajectory through Europa's magnetic environment
│   │   │   │     <flyby>_residuals.png           ← Residuals (model − measured)
│   │   │   │     <flyby>_parameter_test.png      ← Model under 3 extreme parameter sets, measured in grey
│   │   │   │     <flyby>_parameter_error.png     ← Error under the 3 extreme parameter sets
│   │   │   └── parameter_testing_legend.png      ← The three extreme scenarios (legend)
│   │   ├── old figures/                          ← Figures from earlier stages before final output
│   │   ├── secondary field figures/              ← Europa's secondary (induced) field
│   │   │   ├── bsec_heatmaps.mp4                 ← Equatorial-plane heatmaps over time
│   │   │   ├── bsec_heatmaps_fieldlines.mp4      ← Same, with field lines
│   │   │   ├── bsec_t0_2d.png                    ← Snapshot of secondary field lines
│   │   │   ├── bsec_t_complx.mp4                 ← Over time (complex B_sec equation)
│   │   │   └── bsec_t_real.mp4                   ← Over time (real B_sec equation, see notes)
│   │   └── total field figures/                  ← Total field = Jupiter's primary + secondary
│   │       ├── btotal_t_colormap.mp4             ← Streamlines colored by field strength
│   │       ├── btotal_withvectors.mp4            ← Plus induced moment & B_prim vectors
│   │       ├── by_vs_bx_param.png                ← Parametric curve of B_y vs B_x
│   │       └── delta_b_colormap.mp4              ← Streamlines colored by induced deviation
│   └── practice codes/                           ← Figures from preparation exercises
├── matlab/                                       ← MATLAB scripts and Live Scripts (.mlx)
│   ├── main proj/
│   │   ├── europa_flyby_model.mlx                ← MAIN MODEL: flies spacecraft along Galileo trajectories
│   │   ├── .m files/                             ← .m versions of the main project code
│   │   ├── flyby data/                           ← Galileo trajectory/magnetometer TAB files (model input)
│   │   ├── secondary field codes/                ← Heatmaps, field lines, B_sec validity checks
│   │   ├── total field codes/                    ← Colormaps, vectors, B_y vs B_x ellipse
│   │   └── europaimage.jpg                       ← Europa surface texture for visualizations
│   └── practice codes/                           ← Preparation exercise code
├── notes/                                        ← Reference materials
│   ├── Analytical equations for bsec & bprim.pdf ← Derivation of the real primary & secondary equations
│   └── Gyromotion exercise (analytical).pdf      ← Practice exercise derivation
├── .gitignore
├── CITATION.cff
├── LICENSE
└── README.md
```

---

# Data

Galileo trajectory and magnetometer data are from the NASA Planetary Data System (PDS).
Coordinates are in the EPhiO frame.

# Reference

Zimmer, C., Khurana, K. K., & Kivelson, M. G. (2000). Subsurface oceans on Europa and
Callisto: Constraints from Galileo magnetometer observations. *Icarus*, 147, 329–347.

# Citation

If you use this code, please cite it using `CITATION.cff`, or:

> Marton, C. (2026). *Europa Induction Modeling* (v1.0.0) [Software].
> Zenodo. https://doi.org/10.5281/zenodo.23606184

# License

MIT. See `LICENSE`.

---

# Author

**Chayla Marton**

Astrophysics student | Florida Institute of Technology
NASA ICONS Internship, Summer 2026
GitHub: [@cmarton04](https://github.com/cmarton04)

# Acknowledgments

Developed during the NASA Europa ICONS internship under Dr. Carol Paty
(University of Oregon).
