# Approximate measurements from Figures 2–4

A. R. Mansour and K. Hara, *Development of 2D Full-Fluid Moment Model for Partially Magnetized Low-Temperature Plasmas*, [AIAA 2021-3412](https://doi.org/10.2514/6.2021-3412), pp. 4–6.

These estimates come from the published **filled contours**. The authors' underlying numerical data are unavailable here. Use the estimates to compare spatial trends, value bands and symmetry. Contour quantization, saturation and image geometry limit the accuracy. None of these files are inputs to the time integrator.

| Figure | Case | Time (µs) | Fields |
|---|---|---|---|
| 2 | `baseline`, 0 G | approximately 10 | φ, nₑ, Tₑ |
| 3 | `energy`, 100 G | 1, 3, 7, 15 | φ, nₑ, Tₑ |
| 4 | `isothermal`, 100 G | 1, 3, 7, 15 | φ, nₑ |

## Reading the data

`panels.csv` summarizes the 23 panels. Field units are volts (`phi`), 10¹⁵ m⁻³ (`ne`) and eV (`Te`). `maps.npz` holds the corresponding 64 × 64 area averages as float32 arrays in Cartesian order `[y, x]`, increasing up and right. Pixel centers are at fractional coordinates `(i + 0.5)/64`. For example, `np.load("reference/maps.npz")["energy_3_ne"]` gives Fig. 3(b) at 3 µs. The plots do not specify the physical side length.

* `lo`, `hi`, `step` give the colorbar thresholds and contour interval. The outer colors denote open-ended intervals and are assigned their threshold values. `f_lo` and `f_hi` are fractions of source pixels assigned those two colors. Interior bands are assigned their midpoints, with nominal uncertainty of half a step before averaging.
* `center` is the mean of the middle four cells. `mean` and `peak` are the area mean and maximum of the reconstructed map. In particular a peak of 4.5 with nonzero `f_hi` indicates a density **at least** 4.5 × 10¹⁵ m⁻³ somewhere in the panel. A low-end clipped potential can mask a substantial drop near a wall. Neither clipped means nor peaks should be treated as exact values.
* `c4` is ‖a − rot90(a)‖₂ / ‖a‖₂ over the map. Finite contour bins and slight image offsets produce a small residual even for apparently symmetric fields. For density it reaches about 0.014 at 1 µs. Interpret changes relative to this background.
* `m1` and `m4` are |Σ a(θ) exp(−imθ)| / Σ a(θ) on a circle centered in the box with radius 0.30 times the box side. We use 256 equiangular samples and bilinear interpolation. A single radius can miss structures elsewhere. Fourfold symmetry is also built into the geometry. These metrics alone do not establish rotation, its direction, or an instability mechanism.

For instance, the center in Fig. 2 falls in 4.75–5 V, 4–4.5 × 10¹⁵ m⁻³ and 1.2–1.3 eV. The electron density mean there is about 2.6 × 10¹⁵ m⁻³, with a contour half-step of 0.25 × 10¹⁵ m⁻³. It provides a scale for estimating a nearly neutral initial density, subject to net sheath charge. The paper does not report that initial density explicitly.

## Density calibration uncertainty in Figures 3 and 4

The shared density legend shows nine full bands. The green-channel histograms in the four columns instead indicate **7, 10, 10 and 9** interior colors, respectively. Only the 15 µs column matches the shared palette closely. The files here assign the nearest color on the printed bar in every panel. The nominal half-step uncertainty omits this extra ambiguity, and even the saturation thresholds are uncertain at 1, 3 and 7 µs. Avoid interpreting those absolute densities as precise validation targets.

As a sensitivity test we also counted each panel's bands from zero with a fixed step of 0.5 × 10¹⁵ m⁻³. The alternative uses the individual palettes and assumes the **spacing** on the printed bar applies across all panels. Both interpretations agree on the ordering of symmetry loss, while mean density can shift appreciably.

| Fig. 3 density calibration | 1 µs | 3 µs | 7 µs | 15 µs |
|---|---:|---:|---:|---:|
| Mean, printed bar | 2.66 | 2.34 | 2.35 | 2.65 |
| Mean, individual bands | 2.06 | 2.63 | 2.64 | 2.65 |
| C4 mismatch, printed bar | 0.014 | 0.008 | 0.067 | 0.132 |
| C4 mismatch, individual bands | 0.011 | 0.006 | 0.066 | 0.132 |

## Regeneration from the supplied PDF

The data files are included. Only regeneration requires PyMuPDF, tested with version 1.26.6, and NumPy. From the repository root, run

```sh
python reference/digitize.py /path/to/paper.pdf --out /path/to/new/reference
python reference/digitize.py /path/to/paper.pdf --density-by-band --out /path/to/alternative
```

The script expects the embedded raster dimensions from the supplied PDF. It uses manually measured panel interiors and colorbar tick locations, sampling each bar's green channel because it is monotone across the contour bands. It assigns each pixel the nearest band by green value and averages the result over equal cells. Minor aspect-ratio variations are mapped to the unit square. Mixed cells can have values between adjacent midpoint estimates. Printed decimal digits allow repeatable downstream computations and do not imply equivalent measurement precision.
