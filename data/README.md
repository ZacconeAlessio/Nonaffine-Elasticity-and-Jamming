# Data provenance

These files contain approximate coordinates read from vector artwork, not the underlying raw datasets. Decimal places preserve the extraction, not physical accuracy. No PDF is included.

## Shear

Eight marker centres in shear.csv and a sampled theoretical trace in printed_line.csv come from Fig. 1 of [Zaccone and Scossa-Romano (2011)](https://doi.org/10.1103/PhysRevB.83.184205), p. 4. Original simulation source [O’Hern et al., Phys. Rev. E 68, 011306 (2003)](https://doi.org/10.1103/PhysRevE.68.011306). Axes span 0 to 0.6 in excess coordination and 0 to 0.02 in reduced modulus. The dashed trace includes digitization effects. For a separate direct evaluation use unit diameter and stiffness and ρ = 6φ/π at φ = 0.64. This constant-density estimate need not coincide with a curve using varying packing fraction. No slope is optimized.

## Compressed emulsions

The 53 marker centres in emulsion.csv come from Fig. 2(c) of [Schlegel et al. (2016)](https://doi.org/10.1038/srep18724), p. 6. Original experiments by [Jorjadze, Pontani and Brujić, Phys. Rev. Lett. 110, 048302 (2013)](https://doi.org/10.1103/PhysRevLett.110.048302). Values are pressure increments in kPa versus excess coordination. The slightly negative increment is retained. The published horizontal and vertical error bars are not included.

For x = Δz and r = Kcorr/α the printed Eq. (14) gives

$$\Delta P=\alpha f(x),\qquad f(x)=\frac{r x^2+2x^3/3}{z_0^2}.$$

With r = 1.5 as in the plotted legend and z₀ = 10.6 as stated in the paper, the unweighted fit through zero gives α = Σ(f ΔP)/Σ(f²) ≈ 2.54 kPa. This is a new fit. The caption quotes 0.17 kPa. At x = 4 these scales give about 1.51 and 0.10 kPa respectively under the same equation. The normalization difference is unresolved. Do not equate the fitted pressure scale with a directly measured modulus. The pressure example uses the reported ratio 1.5, while the modulus curves use the rounded additive correction 0.087.

## Optional extraction

With PyMuPDF installed, run from the project root using the publisher PDFs in the indicated order.

```bash
python digitize.py /path/to/PRB2011.pdf /path/to/ScientificReports2016.pdf
```

The extraction uses PDF point coordinates specific to these editions. A repaginated or rasterized copy needs recalibration. The script replaces the three derived CSVs. The main notebook only reads them.
