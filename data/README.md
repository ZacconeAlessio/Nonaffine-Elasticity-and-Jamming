# Data provenance

These files contain approximate coordinates read from vector artwork, not the underlying raw datasets. Decimal places preserve the extraction, not physical accuracy. No PDF is included.

## Shear

Eight marker centres in shear.csv and a sampled theoretical trace in printed_line.csv come from Fig. 1 of [Zaccone and Scossa-Romano (2011)](https://doi.org/10.1103/PhysRevB.83.184205), p. 4. Original simulation source [O’Hern et al., Phys. Rev. E 68, 011306 (2003)](https://doi.org/10.1103/PhysRevE.68.011306). Axes span 0 to 0.6 in excess coordination and 0 to 0.02 in reduced modulus. The solid line follows the digitized theory trace directly. The last two samples have the same horizontal position because the printed path ends with a short vertical segment.

For a separate evaluation of Eq. (17), assume monodisperse spheres with unit diameter, reference separation and stiffness. Then ρ = 6φ/π and G = φ Δz/(5π). At Δz = 0.358931, φ = 0.643 gives G ≈ 0.01469 compared with the printed endpoint near 0.01552. The paper quotes φJ ≈ 0.64 as the jamming threshold. This does not specify the density at each point above jamming.

The notebook also estimates a single effective normalization by least squares through the origin on the sampled **theory line alone**, with equal weights for each distinct abscissa and the two terminal ordinates averaged. The result (about 0.683) is a diagnostic of the plotting scale. It is not a measured packing fraction, a new value of φJ or an independent prediction. No constant factor reproduces the entire path exactly. Recovering the original numerical inputs would require the underlying calculation.

## Compressed emulsions

The 54 marker centres in emulsion.csv come from Fig. 2(c) of [Schlegel et al. (2016)](https://doi.org/10.1038/srep18724), p. 6. Original experiments by [Jorjadze, Pontani and Brujić, Phys. Rev. Lett. 110, 048302 (2013)](https://doi.org/10.1103/PhysRevLett.110.048302). Values are pressure increments in kPa versus excess coordination. The slightly negative increment is retained. The published horizontal and vertical error bars are not included.

For x = Δz and r = Kcorr/α the printed Eq. (14) gives

$$\Delta P=\alpha f(x),\qquad f(x)=\frac{r x^2+2x^3/3}{z_0^2}.$$

The original [emulsion study](https://arxiv.org/abs/1210.4116) gives z₀ = 10.6. For fixed r, an unweighted fit through zero gives α = Σ(f ΔP)/Σ(f²). Two different calculations are possible.

| Input | r | α (kPa) | Interpretation |
|---|---:|---:|---|
| Printed curve, 99 uniformly spaced samples | 1.5 | 2.54 | Reconstructed scale with the legend ratio |
| Printed curve, same samples | 1.566 | 2.50 | Sensitivity check with 18 × 0.087 from the text |
| All 54 experimental markers | 1.5 | 2.57 | Independent unweighted refit in comparisons.svg |

The caption reports 0.17 kPa. With the printed equation and legend this gives ΔP ≈ 0.101 kPa at Δz = 4, where the red curve gives about 1.507 kPa. The figure therefore supports a pressure scale of about 2.5 kPa under the printed convention. These are reconstructions, not an author correction or a recovery of the original fit settings.

The previous marker extraction missed the highest point (4.4662, 2.3028 kPa) because the PDF paints its fill and stroke separately. The former 53-point result happened to round to the same value as the independent red-line reconstruction. The new extraction includes all 54 fills and samples the curve separately in emulsion_line.csv. Curve samples are not independent experimental observations.

**Normalization.** Eq. (14) implies K = φ(α Δz + Kcorr) under Δz = z₀ √(φ − φc). If Kcorr denotes a constant additive offset in K itself, the integrated contribution instead equals Kcorr ln(φ/φc). Distinguish the coefficient of φ from the physical jump in K. The numerical estimates above use Eq. (14) as printed.

## Optional extraction

With PyMuPDF installed, run from the project root using the publisher PDFs in the indicated order.

```bash
python digitize.py /path/to/PRB2011.pdf /path/to/ScientificReports2016.pdf
```

The extraction uses PDF point coordinates specific to these editions. A repaginated or rasterized copy needs recalibration. The script replaces the four derived CSVs. The main notebook only reads them.
