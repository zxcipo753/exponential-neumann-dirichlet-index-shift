# An exponential Neumann–Dirichlet index shift on arbitrary bounded open sets

Peiwei Wu and Qian Peng  
December 26, 2026  
Correspondence to [Qian Peng](mailto:qianpeng@student.unimelb.edu.au)

[Read the manuscript](main.pdf) · [LaTeX source](main.tex) · [Arithmetic checks](verify.py) · [Citation metadata](CITATION.cff)

## Results

Let $\Omega\subset\mathbb R^d$ be a nonempty bounded open set. Write $\lambda_k$ for the Dirichlet eigenvalues of the Laplacian and $\mu_j$ for its Neumann min–max levels, starting with $\mu_1=0$. No regularity of the boundary or compactness of the Neumann form embedding is assumed.

**Theorem 1** gives the following comparison for every $d\ge 30$ and every integer $k\ge 1$.

$$
\mu_{k+\lceil d\exp((d-30)/32)\rceil}\le\lambda_k.
$$

**Corollary 2** gives a shift for every $d\ge 2$ and every integer $k\ge 1$.

$$
\mu_{k+\lceil\exp((d-30)/32)\rceil}\le\lambda_k.
$$

This proves [Filonov’s Conjecture 1.5](https://arxiv.org/pdf/2606.30120#page=4) with $C_*=e^{-30/32}$ and $\alpha_*=1/32$. The corollary gives a shift of one when $2\le d<30$. The paper makes no claim of a shift of $d$ on arbitrary bounded open sets in dimensions $3$ through $29$.

## Proof and checks

Two parallel chords of the frequency sphere give a bound on the spherical mean square of the Fourier transform of the indicator of $\Omega$. A truncated quadratic Fourier multiplier bounds the low-frequency mass of the same transform from below. Section 5 compares the two bounds.

The proof is analytic. The companion script uses exact rational arithmetic to check the endpoint inequalities at $d=30$, several algebraic identities, and finite examples of the chord and multiplier calculations. The spectral arguments, the probability laws of the endpoints, and the monotonicity arguments for all larger dimensions are proved in the paper.

Run the checks with Python 3. They need only the standard library and read no files.

```sh
python3 -B verify.py
```

Build the manuscript with Tectonic.

```sh
tectonic main.tex
```

## Citation and license

Wu, Peiwei, and Qian Peng. *An exponential Neumann–Dirichlet index shift on arbitrary bounded open sets*. December 26, 2026.

Released under the [MIT License](LICENSE).
