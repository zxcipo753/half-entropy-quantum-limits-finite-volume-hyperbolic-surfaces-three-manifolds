# Half entropy and quantum limits on finite-volume hyperbolic surfaces and three-manifolds

Qian Peng and Peiwei Wu · December 28, 2026  
Correspondence to [Qian Peng](mailto:qianpeng@student.unimelb.edu.au)

[Preprint](main.pdf) · [LaTeX source](main.tex) · [Finite checks](verify.py) · [Citation](CITATION.cff)

## Results

The curvature is $-1$. Entropy is measured in nats for the time-one map of unit speed geodesic flow. We consider probability semiclassical limits of exact, normalized Laplace eigenfunctions, without a Hecke condition. On a noncompact manifold this requires that the defining subsequence lose no mass at infinity.

* On each fixed compact or finite-area hyperbolic surface $M$ there is a non-effective $\epsilon_M>0$ such that $h_\mu\ge 1/2+\epsilon_M$. The mass on the union of all periodic orbits is at most $1/2-\epsilon_M$.
* On a finite-volume hyperbolic three-manifold, $h_\mu\ge 1$. Equality forces a mixture of the pushforwards of Liouville probabilities on the unit tangent bundles of immersed finite-area totally geodesic surfaces. Hence $h_\mu>1$ when there are no such surfaces.
* In dimension three the total periodic mass is strictly below $1/2$ for each limit. There is a uniform gap for the mass on any fixed finite family of periodic orbits.

The argument gives no uniform three-dimensional entropy gap and does not realize any equality candidate. It leaves open positive periodic mass and the full Rudnick–Sarnak quantum unique ergodicity conjecture.

## Reading guide

Sections 2–4 construct an orbit cost with a separate charge for cusp excursions, propagate each endpoint observation, and couple the resulting paths using their common behavior near time zero. Sections 5–6 compare two forward cubes with a single backward cube and use the large-subset form of the discretized projection theorem. Sections 7–8 estimate exceptional directions in the boundary plane. Proposition 8.1 describes vague limits of sequences of probability quantum limits with entropy tending to one. Section 9 derives the periodic-mass bounds.

## Reproducing the finite checks

From this directory run the following commands before rebuilding the PDF. Python 3.8 or later and the standard library suffice for the program.

~~~sh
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
| Total | 41,486 |

The program uses exact integer and rational arithmetic and raises an exception on failure. The counts refer to finite examples. The program does not verify propagation, limiting path laws, projection or measure-classification theorems, or the main analytic conclusions.

## Building the paper

~~~sh
tectonic main.tex
~~~

The bibliography is included in the source. The checksum manifest covers the six supplied files other than itself, including the hidden metadata file. A fresh PDF build may have different timestamps and a different checksum.
