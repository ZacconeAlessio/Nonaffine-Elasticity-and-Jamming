# Nonaffine elasticity and jamming

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25582307.svg)](https://doi.org/10.5281/zenodo.25582307) · [Cite version 1.0.0](https://doi.org/10.5281/zenodo.25582308)

**How can a packing lose its resistance to shear while still resisting compression?** Explore the Zaccone–Scossa-Romano prediction for the shear modulus, the role of excluded volume in the bulk modulus, and the consequences for the bulk-to-shear ratio and Poisson’s ratio.

[Open the notebook](Jamming.ipynb) · [Run in Colab](https://colab.research.google.com/github/ZacconeAlessio/Nonaffine-Elasticity-and-Jamming/blob/main/Jamming.ipynb) · [Illustrated introduction](https://zacconealessio.github.io/nonaffine-elasticity.html) · [Data and provenance](data/README.md)

For isotropic three-dimensional networks of central springs, the analytical approximation gives **G = ρ κ R₀² (z − 6) / 30**. The prefactor lets you compare the magnitude of the shear modulus with simulations once the number density, spring stiffness and bond length are specified. [Compare with O’Hern et al.](comparisons.svg) using the points and theory curve digitized from [Fig. 1 of Zaccone & Scossa-Romano (2011)](https://doi.org/10.1103/PhysRevB.83.184205).

![Shear modulus, bulk modulus, bulk-to-shear ratio and Poisson ratio](moduli.svg)

## Run locally

Use Python 3.10+ in a fresh environment. The examples use reduced units and require no network connection after installation.

```bash
git clone https://github.com/ZacconeAlessio/Nonaffine-Elasticity-and-Jamming.git
cd Nonaffine-Elasticity-and-Jamming
python -m pip install -r requirements.txt
python -m unittest -v
python figures.py
python -m pip install jupyterlab
python -m jupyter lab Jamming.ipynb
```

For a quick comparison in Python, set the coordination to 6.1 and change the model.

```python
from elasticity import theory, network, response

for model in ("network", "packing", "full"):
    print(model, theory(6.1, model=model))

x, pairs, box = network(N=48, z=8, seed=7)
r = response(x, pairs, box)
for key in ("GA", "GNA", "G", "KA", "KNA", "K", "K_over_G", "nu"):
    print(key, r[key])
```

## From local forces to the macroscopic moduli

A uniform strain can leave a residual force on each particle. The particles move again to restore force balance. The energy released by this nonaffine motion reduces the measured stiffness. The size of the reduction depends on the strain channel. Neighbours on opposite sides of a particle can cancel forces particularly effectively during isotropic compression.

Let $x=z-6$ be excess coordination in three dimensions and $S=(N/V)\kappa R_0^2$ the modulus scale. For isotropic orientations the average of $n_x^2 n_y^2$ is $1/15$. Counting each bond once gives $Nz/2$ bonds. Thus the affine shear modulus is $Sz/30$. In the isotropic approximation of [Zaccone and Scossa-Romano (2011), Eq. 17](https://doi.org/10.1103/PhysRevB.83.184205), nonaffine relaxation subtracts $6S/30$. Under unit volumetric strain each bond extends by $R_0/3$, giving the affine bulk modulus $Sz/18$.

| Model in theory() | G/S | K/S | K/G as z → 6⁺ | ν as z → 6⁺ |
|---|---|---|---|---|
| network | x/30 | x/18 | 5/3 | 0.25 |
| packing | x/30 | x/18 + 0.087 | ∞ | 0.5 |
| full | x/30 + 0.0218 | x/18 + 0.087 | ≈ 3.99 | ≈ 0.384 |

The second row follows the plotting approximation in [Schlegel et al. (2016), Fig. 2](https://doi.org/10.1038/srep18724). The third retains both approximate offsets from the text. Neglecting the small shear offset changes the limiting ratio qualitatively. The nonzero shear intercept in the full expression is a limitation of that approximation. The coefficients are model specific. For the 3D isotropic projection,

$$\nu=\frac{3K-2G}{2(3K+G)}.$$

At exactly zero stiffness in both channels the ratios are undefined. The code returns NaN there. The 2D theory in [Zaccone and Terentjev (2014)](https://doi.org/10.1063/1.4862403) uses a different conversion. For an intrinsically isotropic 2D solid it is $(K-G)/(K+G)$.

## Two checks against published observations

![Digitized sphere simulation and emulsion pressure measurements](comparisons.svg)

The left panel reconstructs Fig. 1 of the 2011 PRB from the published simulation markers and theoretical curve. The solid line traces the published theoretical curve. The notebook separately evaluates Eq. (17) at fixed packing fraction and checks its normalization against that trace. The simulation points play no role in the normalization check. The right panel shows a new one-parameter fit to pressure data. See the [normalization and fit notes](data/README.md) for the distinction between the reported and recalculated scales. Pressure increments are not direct measurements of K.

## Independent spring-network calculation

![Six network realizations at each coordination and an example vibrational spectrum](numerical.svg)

Each graph starts from uniformly random sites in a periodic cube. Pivoted QR selects a rigid backbone from short candidate bonds. Additional bonds increase z. This creates a controlled family of unstressed networks with geometric correlations and finite-size effects. It does not simulate the compression of repulsive spheres. Each series averages six seeds, with the same backbone across coordination values for each seed. Error bars show one sample standard deviation. Here $S=(N/V)\langle\kappa r^2\rangle$ uses the actual bond lengths.

For a compatibility matrix $B$, diagonal stiffness matrix $D$ and affine extensions $a$ per unit strain, the change in energy is

$$\Delta U=\tfrac12(Bu+a\epsilon)^T D(Bu+a\epsilon).$$

The Hessian is $H=B^TDB$ and the force per unit imposed strain is $\Xi=-B^TDa$. Relaxing internal coordinates gives

$$M=M_A-M_{NA}=\frac{a^TDa}{V}-\frac{1}{V}\sum_{\lambda_p>0}\frac{|e_p^T\Xi|^2}{\lambda_p}.$$

The solver also evaluates the residual energy directly to avoid cancellation. The tests independently minimize the extension norm by least squares. The volume channel uses strain I/3. The five traceless strains each have squared Frobenius norm 1/2. Their average gives the isotropic projection of G. Individual directional Poisson ratios in an anisotropic sample require the compliance tensor.

### Use your own contact list

Pass Cartesian positions (N × 3), unique zero-based integer pairs (M × 2), scalar or orthorhombic box lengths, and positive stiffnesses (scalar or per bond). Use a single nearest image per pair, with no half-box ties. Exclude rattlers consistently. All rest lengths reset to the supplied geometry. There is no prestress, bending, tangential friction or thermal relaxation. The dense eigensolver is for small systems. Nullity above three flags additional zero modes. Inspect the relative cutoff before interpreting near-zero results. Frequencies assume unit masses.

### Cross-check local inversion symmetry

The full ordered tensor sums all nine strain channels with bond weights κr. FIS_xy is the local, directed shear-channel version. Its denominator can vanish and individual values can be negative. FIS_all is a global ratio of sums. A local descriptor alone does not determine the Hessian inverse or the modulus.

Clone [FIS-atomistic](https://github.com/ZacconeAlessio/FIS-atomistic) beside this repository. From this directory use the following cross-check with unit stiffness. It passes exactly the same periodic bonds to both calculations.

```python
import sys
sys.path.insert(0, "../FIS-atomistic")
import fis_atomistic
from elasticity import network, fis_check
local = fis_check(fis_atomistic, *network())
```

## References by research question

- **Shear modulus and the analytical prefactor** — A. Zaccone and E. Scossa-Romano, [Phys. Rev. B 83, 184205 (2011)](https://doi.org/10.1103/PhysRevB.83.184205).
- **Short-range correlations and Poisson’s ratio** — A. Zaccone and E. M. Terentjev, [J. Appl. Phys. 115, 033510 (2014)](https://doi.org/10.1063/1.4862403).
- **Excluded volume and compressed emulsions** — M. Schlegel, J. Brujić, E. M. Terentjev and A. Zaccone, [Sci. Rep. 6, 18724 (2016)](https://doi.org/10.1038/srep18724).
- **Local inversion symmetry and vibrations** — R. Milkus and A. Zaccone, [Phys. Rev. B 93, 094204 (2016)](https://doi.org/10.1103/PhysRevB.93.094204).
- **Derivation of elasticity** — A. Zaccone, [Theory of Disordered Solids, Ch. 2 (2023)](https://doi.org/10.1007/978-3-031-24706-4_2).
- **Jamming and the viscosity connection** — A. Zaccone, [J. Appl. Phys. 137, 050901 (2025)](https://doi.org/10.1063/5.0245684).

For reuse, cite the particular methods and original data sources used in your work. The scripts are educational implementations. They are separate from the original simulation codes.

## License

The [MIT license](LICENSE) covers the original code, including notebook code cells. Figures, article text, digitized datasets and third-party material are excluded. See [data provenance](data/README.md).

## Explore related research software

- [NALD_atomistic](https://github.com/ZacconeAlessio/NALD_atomistic) — Atomistic viscoelasticity and experimental time-scale bridging.
- [NALD_coarse-grained](https://github.com/ZacconeAlessio/NALD_coarse-grained) — Frequency-dependent storage and loss moduli from coarse-grained models.
- [NALD_viscosity](https://github.com/ZacconeAlessio/NALD_viscosity) — Microscopic shear viscosity and developing bulk-viscosity tools.

## Stay updated

[Follow Alessio Zaccone on GitHub](https://github.com/ZacconeAlessio) for new research software, analytical models and reproducible examples in nonaffine elasticity, glass physics, rheology and jamming.

## Research background and original publications

- [2011 analytical shear modulus and jamming benchmarks](https://zacconealessio.github.io/paper-nonaffine-elasticity-2011.html)
- [2025 jamming perspective](https://zacconealessio.github.io/paper-jamming-perspective-2025.html)
- [2017 microscopic viscoelasticity and creep](https://zacconealessio.github.io/paper-viscoelasticity-2017.html)

These pages provide bibliographic details, physical assumptions and links to the original journal articles.


## Open-access tutorial

Alessio Zaccone, [The mathematics of jamming: A tutorial](https://arxiv.org/abs/2612.50994), arXiv:2612.50994 (2026), covers the analytical prefactor, the bulk modulus, finite-size effects, viscoelasticity and creep. The [tutorial page](https://zacconealessio.github.io/paper-jamming-tutorial-2026.html) links the paper to these reproducible examples.
