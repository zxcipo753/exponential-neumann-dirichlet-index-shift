# An exponential Neumann–Dirichlet index shift on arbitrary bounded open sets

Peiwei Wu and Qian Peng · December 26, 2026  
Corresponding author [Qian Peng](mailto:zxcipo753@gmail.com)

[Manuscript](main.pdf) · [LaTeX source](main.tex) · [Five-dimensional certificates](verify_d5.py) · [Other certificate data](certificates.json) · [Citation](CITATION.cff)

## Main result

**Theorem 1.** For every integer $d\ge5$, every nonempty bounded open set $\Omega\subset\mathbb R^d$ and every integer $k\ge1$,

$$
\mu_{k+d}(\Omega)\le\lambda_k(\Omega).
$$

Here $\lambda_k$ is the $k$th Dirichlet eigenvalue of the Laplacian and $\mu_j$ is the $j$th Neumann min–max level on $H^1(\Omega)$. Both lists start at one and count multiplicities, with $\mu_1=0$. No convexity, connectivity, boundary regularity or compactness of the Neumann form embedding is assumed.

| Result | Dimension | Shift $G$ in $\mu_{k+G}\le\lambda_k$ | Indices |
| --- | --- | --- | --- |
| Theorem 1 | $d\ge5$ | $d$ | All $k\ge1$ |
| Theorem 2 | $d\ge30$ | $\lceil d\exp((d-30)/32)\rceil$ | All $k\ge1$ |
| Corollary 3 | $d\ge2$ | $\lceil\exp((d-30)/32)\rceil$ | All $k\ge1$ |
| Proposition 4 | $d=5$ | $j+1$ for integers $j\ge1$ | $k\ge3200(7/5)^{5/2}j^6$ |
| Proposition 4 | $d=4$ | $4$ | $k=2$ or $k\ge(9/4)\cdot10^{24}$ |

Corollary 3 proves [Filonov’s Conjecture 1.5](https://arxiv.org/pdf/2606.30120#page=4) with $C_*=e^{-30/32}$ and $\alpha_*=1/32$. [Le’s Theorem 1.1](https://hexagonmath.org/2612.06289) covers the first index in all dimensions. The general strict comparison and the all-index shift by the dimension in dimensions three and four remain outside the conclusions of this paper.

## Proof in dimension five

Section 11.1 uses Le’s theorem for $k=1$. For $2\le k\le4$, two disjoint Dirichlet test functions give a volume lower bound and the Neumann count gives more than eight levels. For $k\ge5$, Section 12 scales a putative counterexample to $\lambda_k<1<\mu_{k+5}$. Write $M=|\Omega|\omega_5/(2\pi)^5$ after scaling, where $\omega_5$ is the unit ball volume. The Dirichlet count $m$ below one and the Neumann count $n$ up to one must satisfy $k\le m\le n\le k+4$.

| Step | Certificate | Consequence under the gap assumption |
| --- | --- | --- |
| §12.1 | Eight heat-trace comparisons | $M>10.55$, with stronger lower bounds through $k=12$ |
| §§12.2–12.5 | First four rows, $10.55\le M\le18.12$ | $n>k+4$ for every admissible index |
| §12.5 | Next five rows, $18.12\le M\le512$ | $n-m>4$ |
| §12.6 | Three bounded intervals and one unbounded interval, $M\ge512$ | $n-m>4$ at every index |

The signed multiplier error, the Dirichlet projection and the transverse Neumann trial spaces are all integrated against the same radial Fourier probability. Appendix B explains the continuous estimates and the finite arithmetic. In row 3 of §12.5, on $[15.04,17.11]$, the certified lower margin rounds to $0.008711$. The verifier checks the strict bound $>0.008$.

## Verification

| File | Scope |
| --- | --- |
| [verify_d5.py](verify_d5.py) | The heat table, the nine rows, the shell bound and the four large-volume rows of §12. All coefficients are embedded in the script. |
| [verify_d_6_to_29.py](verify_d_6_to_29.py) | The 37 intervals for dimensions 6–29, five supplementary intervals in dimension five, the low-index bounds and the constants for Proposition 4. See Appendix A. |
| [certificates.json](certificates.json) | The 42 rows read by the preceding script. A null upper endpoint means infinity. |
| [verify_d_ge_30.py](verify_d_ge_30.py) | Rational endpoint inequalities, algebraic identities and finite examples for the analytic high-dimensional proof. |
| [check_forms.py](check_forms.py) | Independent rational rank checks for 28 dimension and degree pairs in dimensions 2–8. |

The scripts verify finite inequalities and identities. The min–max arguments, trace identities, estimates between nodes and passage to the spectral comparisons are proved in the manuscript. The radial examples, the extra $[220,512]$ check and the separate four-dimensional checks in the five-dimensional script are auxiliary. Its first large-volume row uses $k\ge512$. Only the last four rows enter §12.6.

## Reproduction

The checks run offline without an optimizer. Use Python 3.13 with the pinned dependency installed in the active environment. The two interval verifiers use python-flint. Isolated mode excludes user-site packages.

~~~sh
python3 -m venv .venv
. .venv/bin/activate
python3 -m pip install -r requirements.txt
python3 -I -B -W error verify_d5.py
python3 -I -B -W error verify_d_6_to_29.py
python3 -I -B -W error verify_d_ge_30.py
python3 -I -B -W error check_forms.py
tectonic main.tex
~~~

The [MIT license](LICENSE) applies.
