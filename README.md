# Half entropy and quantum limits on finite-volume hyperbolic surfaces and three-manifolds

Qian Peng and Peiwei Wu · December 28, 2026  
Correspondence to [Qian Peng](mailto:qianpeng@student.unimelb.edu.au)

[Revised source](main.tex) · [Finite checks](verify.py) · [Citation](CITATION.cff) · [First release](https://doi.org/10.5281/zenodo.25718221)

## Versions

The date above is the first release date. The PDF distributed with v1.0.0 describes the original theorems. In particular, it gives a manifold-dependent surface gap and a three-dimensional equality criterion. Any `main.pdf` alongside this revision is that historical PDF. The revised results below are in `main.tex`. The source archive excludes the historical PDF. No new release number has been assigned.

## Results in the revised source

Let $M$ be a complete connected hyperbolic manifold without boundary of dimension $n+1$, with curvature $-1$ and $n=1$ or $2$. Each sequence is on a fixed base. Entropy is measured in nats for the time-one map of the unit speed geodesic flow. No Hecke condition is imposed.

There are absolute $\epsilon,\eta>0$ such that for a semiclassical limit $\mu$ of unit states satisfying

$$
\limsup_{h\to0}\frac{\log(1/h)}h\|(-h^2\Delta-1)u_h\|_2\le\eta,
\qquad m_0=\mu(T^*M)\ge 1-\eta,
$$

the probability $\nu=\mu/m_0$ has $h_\nu\ge n(1/2+\epsilon)$ and $\nu(\mathcal P)\le 1/2-\epsilon$ for the union $\mathcal P$ of all periodic orbits. This includes every probability quantum limit of exact eigenfunctions in finite volume. The constants are non-effective. The theorem leaves open positive periodic mass for eigenfunctions and does not prove quantum unique ergodicity.

* Write $\beta=\pi_*\nu$. For countably many disjoint volume-null Borel sets $D_j$ with Hausdorff dimensions $s_j$, the sum of $(1-(s_j-1)_+/2)\beta(D_j)$ is at most $1/2-\epsilon$. On a surface the absolutely continuous part of $\beta$ has mass at least $2\epsilon$.
* In dimension three every Borel set $D$ of Hausdorff dimension at most two satisfies $2\nu(\mathcal P)+\nu(\pi^{-1}D\setminus\mathcal P)\le1-2\epsilon$. This includes countable unions of immersed smooth surfaces.
* The same estimates hold for scalar observations on unitary flat bundles of varying fiber and holonomy, including observations summed over the sheets of varying covers of a fixed base.
* If the critical exponent of the group is less than $n(1/2+\epsilon)$, Corollary 4 gives a lower bound on the sum of the scaled residual and the norm outside each prescribed compact set. The frequency threshold can depend on the manifold and the set.
* Corollary 5 permits any surviving mass $m_0>0$ if, for some $c>0$, the liminf of the mass inside a ball of radius $c\log(1/h)$ about a fixed point is $m_0$. Equation (9.2) gives a more general test using the distribution of rescaled distances and disjoint transition regions. The allowed scaled residual is then $\eta\sqrt{m_0}$.

## Reading guide

Sections 2–4 count lifts through the thin part, descend finite-range operators and couple endpoint costs using a shared short observation. Sections 5–6 force equality on dual intervals and compare two forward cubes against one backward cube. Section 7 proves the required real and complex projection estimates. In Section 8 the remaining complex case gives a common circle. A count of close projected pairs and cancellation along the tangent exclude that case. Section 9 estimates the dimension of base projections by counting orbit names. It also proves the bundle and escape estimates. Appendix A gives a separate criterion using expanding lines.

## Reproducing the finite checks

Python 3.8 or later with its standard library suffices. Run these commands before any local rebuild.

~~~sh
export OMP_NUM_THREADS=1
shasum -a 256 -c SHA256SUMS.txt
python3 -I -B verify.py
~~~

| Finite tests | Cases |
|---|---:|
| Word prices, branching and offsets | 605 |
| Poisson kernels, mixed derivatives and scalar ratios | 3,600 |
| Determinant polynomial, coefficient bound and strip exponents | 31,200 |
| Weighted matching for a rational isometry | 3,888 |
| Complementary increments in finite profiles | 2,031 |
| Fourier fourth moments, covariance and flat examples | 162 |
| Complex scalar identities and tangential scales | 18,311 |
| Total | 59,797 |

The checks use integers and rational numbers. Failure raises an exception. These examples cover only the stated finite calculations. All propagation, limiting, projection, measure-theoretic and entropy arguments are analytic.

## Building the paper

The bibliography is included in the source. Run `tectonic main.tex` in a fresh directory containing the revised source to build the corresponding PDF. Within the source archive, `SHA256SUMS.txt` covers the five companion files including the hidden `.zenodo.json`. In the full directory the manifest also covers the historical PDF and the source archive.
