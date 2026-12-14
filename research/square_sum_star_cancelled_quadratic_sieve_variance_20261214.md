# Cubic local cancellation improves the sharp center-two star rate

Let H(r) be the minimum largest label of an induced square-sum subdivided r-star with center label 2. Then
```
16r²/9 − O(r) ≤ H(r)
             ≤ 16r²/9 + O(r² / ((log log r)² log log log r)).
```
The new ingredient is an exact cancellation between the joint-test penalty at distinct residues and the coincidence bonus at equal residues. Averaging over **unit** gap residues turns a quadratic local error into a cubic one. This strengthens the [physical-window estimate](https://github.com/eliottcassidy2000/math/commit/15533ad139e1c8efeb0f210af6d5aeac7586221c); it does not change the sharp leading coefficient or solve a general square-sum embedding problem.

## Keep the contact geometry and the physical window

Use the [sharp center-two incidence proof](https://github.com/eliottcassidy2000/math/commit/ea90b44964f5357d20b2ae6ea984e641c7689211). Ports are t²−2 for t odd or divisible by four, with M/L≤t≤M. A passing prime gap q gives the leaf q(2t+q)+2. Choose, for large M,
```
z = floor(log log M), L = z³, Q = exp(log M/(100 log log M)),
Z = 2LQ, W = 16 times the product of odd primes up to z.
```
For each admissible class of t mod W, choose one reduced class of q mod W as in the incidence proof. The gap bank consists of the n primes q in that class in [Q,2Q]. By [Siegel–Walfisz](https://annals.math.princeton.edu/wp-content/uploads/annals-v161-n3-p11.pdf), n is asymptotic to Q/(φ(W) log Q), uniformly in the class: W is bounded by a fixed power of log Q. Both q>L and the required roughness cutoff Z=2LQ are retained.

We use Kaczynski's one- and two-gap physical-window truncation. Its estimates still hold with L=z³: log Z=log Q+O(log z), so Bonferroni to order about 20 log log M still uses products at most M^(1/4), and the sum of local rejection rates stays below 3 log log M for large M. Its normalized additive error is O((log M)^(-15)+W M^(-3/4) log M) per single or joint test. The CRT one-gap success probability E=∏_(z<ℓ≤Z)(1−1/ℓ) is ≫1/log Z. Thus this physical error, divided by E², is o(1/(z² log z)).

## Compute the signed off-diagonal correction before bounding it

At a sieve prime ℓ, put v=ℓ−1. For two named gap primes q≠q′, the normalized joint local probability is 1+1/v if ℓ divides q−q′, and 1−1/v² otherwise. Equivalently it is
```
(1−1/v²) times (1 + 1_{ℓ divides q−q′}/(ℓ−2)).
```
The important point is that the negative factor must not be discarded before averaging. Let C=∏_(z<ℓ≤Z)(1−1/(ℓ−1)²), and expand the second product over squarefree d supported on the same primes, with weight g(d)=∏_(ℓ|d)(ℓ−2)^(-1). For fixed q, average over distinct q′; the expansion now asks for q′≡q modulo d.

For d≤D₀=(log M)^12, q is coprime to d and Wd is still polylogarithmic in Q. Uniform Siegel–Walfisz gives the conditional fraction 1/φ(d) with an error smaller than every fixed inverse power of log M; using all q′ instead of distinct q′ for an upper estimate is harmless here. The weighted sum over d≤D₀ retains a negligible total error since the list has polylogarithmic size and the weights are at most one. For D₀<d≤√Q, [Montgomery–Vaughan Brun–Titchmarsh](https://www.cambridge.org/core/journals/mathematika/article/abs/large-sieve/2B0269C6D6662EED351C6C06AA8D62ED) gives O(1/φ(d)), since W=Q^o(1); summing g(d)/φ(d) gives O(D₀^(-1/2)) by elementary divisor/totient bounds. For d>√Q, each nonzero difference contributes O(Q^(-1/4)) by the same bounds and τ(|q−q′|)=Q^o(1). Only this last estimate needs q′ distinct.

Consequently the normalized average, using n² in the off-diagonal sum, is bounded above by
```
C * ∏_(z<ℓ≤Z) (1+1/[(ℓ−2)(ℓ−1)]) + o(1/(z² log z))
 = ∏_(z<ℓ≤Z) (1+1/(ℓ−1)³) + o(1/(z² log z)).
```
The identity is exact prime by prime: the conditional chance of a common residue among gap primes is 1/(ℓ−1), not 1/ℓ. Chebyshev's prime counting bound and dyadic summation give a total cubic excess O(1/(z² log z)). The diagonal 1/(nE) is negligible. Including the physical-window errors yields relative variance O(1/(z² log z)) and hence the same failure bound for the chance that no gap passes.

## Height and archive connections

Discarding the bottom M/L ports costs O(M/z³), also within the error bound. There are therefore at least 3M/4 − O(M/(z² log z)) usable roots. The old incidence proof gives induced labels with leaf height O(MQ+Q²)=o(M²). Take M=4r/3+O(r/(z² log z)) with a sufficient positive correction. The existing 3–4–5 port matching gives the lower bound 16r²/9−O(r).

- [March taxicab tournament ledger](https://github.com/eliottcassidy2000/math/blob/169b72826a3e0bb6b42837e8a10d05933510723f/07-reflections/taxicab-geometry-and-pi.md): the metric used to count a window changes what an average can mean; a Gaussian limit is not a certificate for a physical shell.
- [September Pythagorean semicircle](https://github.com/eliottcassidy2000/math/blob/1bd9a0c15d0539c6c986cb9c45338745fbb5109c/05-knowledge/results/collatz_mod6_20260917_pythagorean_semicircle.md): the marked odd-square relation is literal; an unmarked geometric coincidence need not persist. Here the separate leaf-gap factor is kept in the incidence proof.
- [November parity-prime cutoff](https://github.com/eliottcassidy2000/math/blob/f55fc066ec01a2cbd2e1cbb0b1187bb629cb0cb9/session197/orbit-wildcard/PARITY_PRIMES.md): small-prime conditioning and tail primes can play genuinely different roles. Here the prefactor from different-residue pairs has to be carried through the tail average, not discarded.

This uses only one- and two-gap tests. To improve the failure rate further, one must either exploit lower-tail information beyond the second moment or change how the small primes are conditioned.
