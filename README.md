# An exponential Neumann–Dirichlet index shift on arbitrary bounded open sets

Peiwei Wu and Qian Peng · December 26, 2026  
Corresponding author [Qian Peng](mailto:qianpeng@student.unimelb.edu.au)

[Manuscript](main.pdf) · [LaTeX source](main.tex) · [Certificate data](certificates.json) · [Citation](CITATION.cff)

## Results

Let $\Omega\subset\mathbb R^d$ be a nonempty bounded open set. Write $\lambda_k$ for the Dirichlet eigenvalues of the Laplacian and $\mu_j$ for its Neumann min–max levels, with multiplicities and $\mu_1=0$. The comparison requires no connectivity, boundary regularity or compactness of the Neumann form embedding.

**Corollary 4** gives the uniform comparison

$$
\mu_{k+d}(\Omega)\le\lambda_k(\Omega)
\qquad (d\ge6,\ k\ge1).
$$

The two parts of the proof yield the following index shifts for every positive integer $k$.

| Result | Dimension | Guaranteed shift $G$ in $\mu_{k+G}\le\lambda_k$ |
| --- | --- | --- |
| Theorem 1 | $d\ge30$ | $\lceil d\exp((d-30)/32)\rceil$ |
| Corollary 2 | $d\ge2$ | $\lceil\exp((d-30)/32)\rceil$ |
| Theorem 3 | $6\le d\le29$ | $d$ |

Corollary 2 proves [Filonov’s Conjecture 1.5](https://arxiv.org/pdf/2606.30120#page=4) with $C_*=e^{-30/32}$ and $\alpha_*=1/32$.

**Proposition 9** gives further ranges.

- In dimension five, $\mu_{k+2}\le\lambda_k$ for every $k\ge1$. More generally, $\mu_{k+j+1}\le\lambda_k$ for positive integers $j$ and $k\ge3200(7/5)^{5/2}j^6$. The shift by five holds for $2\le k\le4$ and for $k\ge30\,396\,951$.
- In dimension four, the shift by four holds for $k=2$ and for $k\ge(9/4)\cdot10^{24}$.

[Le’s first-threshold theorem](https://hexagonmath.org/2612.06289) separately covers $k=1$ in these dimensions. The manuscript leaves the general strict inequality and the all-index shift by $d$ in dimensions three through five unresolved.

## Proof and verification

Pairing parallel chords of the frequency sphere controls the density of the radial Fourier probability associated with the set. In high dimensions a truncated quadratic multiplier forces more low-frequency mass than this bound permits under a putative failure. In the lower range a signed Dirichlet multiplier and a transverse Neumann count measure the same probability. The certificates combine the two estimates with constraints from spherical harmonics, translations and rearrangement.

| File | Scope |
| --- | --- |
| [verify_d_ge_30.py](verify_d_ge_30.py) | Exact rational endpoint inequalities, algebraic checks and finite examples for the analytic proof in Sections 3–5. |
| [verify_d_6_to_29.py](verify_d_6_to_29.py) | Checks the 37 intervals for Theorem 3 and the five supplementary intervals in dimension five. Also checks the Bessel and heat bounds, the low-index inequalities, the large-index constants and the margins in Appendix A. |
| [certificates.json](certificates.json) | All 42 sets of rational parameters, in order of dimension and volume. A null upper endpoint means infinity. |
| [check_forms.py](check_forms.py) | Independent rational rank computations for 28 dimension and degree pairs in dimensions two through eight. |

Appendix A derives the continuous bounds between mesh points and on the unbounded rays. The verifier parses decimals exactly and uses rational polynomials and outward-rounded Arb balls. Its separate five-dimensional radial model and the exterior algebra checks are auxiliary. The variational arguments and the passage from the scalar inequalities to the spectral results are proved in the manuscript.

## Reproduction

The checks were tested with Python 3.13.5 and python-flint 0.9.0. Only the interval verifier needs python-flint. Once the dependency is installed, the scripts run offline and require no numerical optimizer. Run from this directory.

~~~sh
python3 -m pip install -r requirements.txt
python3 -B verify_d_ge_30.py
python3 -B verify_d_6_to_29.py
python3 -B check_forms.py
~~~

Build the manuscript with Tectonic.

~~~sh
tectonic main.tex
~~~

The [MIT license](LICENSE) applies.
