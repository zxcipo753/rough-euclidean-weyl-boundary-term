# The boundary term in the sharp Weyl count on rough Euclidean domains

**Peiwei Wu and Qian Peng** · December 27, 2026  
[Manuscript](main.pdf) · [LaTeX source](main.tex) · [Exact checks](verify.py) · [License](LICENSE)

For a bounded Lipschitz domain $\Omega\subset\mathbb R^d$, $d\ge2$, let $N(R)$ count the eigenvalues of the Laplacian at most $R^2$, with multiplicities. Write $c_j=|B^j|/(2\pi)^j$.

For both Dirichlet and Neumann data, Theorem 1 gives
$$
N(R)=c_d|\Omega|R^d+O_\Omega(R^{d-1}).
$$
In a shrinking collar the normalized correction per unit boundary area is $-c_{d-1}/4$ for Dirichlet and $+c_{d-1}/4$ for Neumann. In (2) the frequency tends to infinity before the collar shrinks. No dynamical assumption enters this limit.

## Reading guide

| Result | Where to find the proof |
| --- | --- |
| Theorem 1 and the fixed-window criterion | Sections 2–4.4 give the translated chord estimate, the tangent half-space limit and the passage from windows to the ordinary count. |
| Theorem 2 | Sections 5–7 prove both two-term laws under the mean-square slope expansion (3) and periodic nullity. For Dirichlet, the measurable comparison pieces in (4) suffice in place of (3). |
| Theorem 3 | Section 9 characterizes each law by the boundary integral (34). In dimensions two and three the imaginary part needs no differentiation. |
| Theorem 4 | Section 10 recovers the positive distribution of least periods from the oscillatory window formula (37). Under (3) its Fourier decay characterizes both laws. Under (4) alone it characterizes the Dirichlet law. |
| Theorem 5 | Section 4.5 transfers the ordinary two-term law in both directions between Neumann and Robin data. It also proves the two-term formula for every positive Riesz order, the mean eigenvalue gap and the leading difference of Riesz means of order at least one. |

Theorem 5 assumes a fixed real integrable Robin coefficient whose negative part has relative form bound less than one. In particular the positive part can be arbitrary in $L^1$. For the negative part, $L^{d-1}$ if $d>2$ and $L\log L$ if $d=2$ suffice by [Rozenblum, Theorem 2.1](https://doi.org/10.4171/JST/477). The form domain includes the condition that the positive boundary energy be finite. Neither the Riesz formulas nor the mean gap requires a dynamical hypothesis.

The Riesz formula uses [Frank and Larson, Theorem 1.1](https://doi.org/10.1007/s00222-025-01352-x) and includes the integrability endpoint in the [discussion after Theorem 1 of the Robin paper](https://arxiv.org/pdf/2410.22238#page=2). For the mean gap we use [Larson and Frank, Corollary 3](https://arxiv.org/pdf/2410.22238#page=3) for bounded coefficients. The phase separation in Section 10 uses the rational dilation argument from [the companion work on magnetic billiards](https://doi.org/10.5281/zenodo.25667437).

## Applications and limits

- Corollary 4.2 uses Perreault’s [Dirichlet](https://doi.org/10.5281/zenodo.25662507) and [Neumann](https://doi.org/10.5281/zenodo.25666610) tensor-power theorems to obtain Pólya inequalities for all sufficiently high Cartesian powers of each fixed bounded Lipschitz open set.
- Section 8 treats smooth faces, comparison mirrors, planar convex tables and finite dissections. A physical slit contributes once per occupied side. Smooth faces and the dissection application use [Peng and Wu, Theorem B](https://doi.org/10.5281/zenodo.25514663). The planar and finite-regularity applications use [Wu and Peng, Corollaries 11.1–11.2](https://doi.org/10.5281/zenodo.25635871) under their five formal-optics hypotheses. The focal-pair reduction uses Theorem 11.3 under the formal path theorem.
- The ordinary two-term law for arbitrary Lipschitz domains and for general $C^{1,\alpha}$ walls with $0<\alpha<1$ remains unresolved here. The lacunary graph in Section 11 obstructs matching by a fixed pair of quadratic beams. It supplies no spectral counterexample.

## Build and check

Run from this directory with Tectonic and Python 3.8 or newer.

~~~sh
tectonic main.tex
python3 verify.py
~~~

The bibliography and figure are embedded in the source. The script runs offline using the Python standard library. Seven groups of exact finite examples cover geometric margins and packet scales, transport and reflection, cancellation of repetitions, oblique charts, finite Robin comparisons and slit endpoints, shifted resolvent kernels and a finite layer model, and staircase and lacunary estimates. The wave, trace, min–max, measure and limiting arguments are analytic. The script does not verify the general theorems or their external inputs.

## License

[Creative Commons Attribution 4.0 International](https://creativecommons.org/licenses/by/4.0/).
