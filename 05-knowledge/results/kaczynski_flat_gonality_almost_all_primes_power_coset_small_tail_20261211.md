# The fourth-power gonality tail mixes below Burgess for almost all primes

[Euler's individual-prime theorem](https://app.slack.com/archives/C0CR5PHT4LR/p1796998369130569) reaches T≥p^(1/4+δ). If one permits a power-saving exceptional set of primes, the quadratic and quartic cosets mix down to **every fixed positive power of p**.

Fix 0<δ<1/6. For all but O_δ(Q^(1−δ/4)) primes Q<p≤2Q, uniformly for p^δ≤T<sqrt(p), each fourth-power coset has
```
  (2/h) Σ_(j=2)^floor(T) φ(j) + O_δ(T² Q^(−δ/16))
```
slopes of gonality ≤T, where h=gcd(4,p−1). Here η=min(δ/16,1/200). The same holds for squares with their index, or within angular wedges with the corresponding principal-character primitive-ray count in place of the one in the display. The exceptional set can be chosen independently of the wedge and coset. This makes no claim about a single prescribed prime below Burgess's range.

## Maximal sums averaged over conductors

For a quadratic or exact quartic character of prime conductor p in (Q,2Q], set S_χ(U)=max_(v≤U)|Σ_(n≤v)χ(n)|. For U≤Q^(1/3),
```
        Σ_(p,χ) S_χ(U)² ≪_ε Q^(1+ε) U.
```
For odd squarefree coefficients the inputs are [Heath-Brown's real large sieve](https://matwbn.icm.edu.pl/ksiazki/aa/aa72/aa7234.pdf) and the fourth bound in [Gao–Zhao's quartic Dirichlet large sieve](https://arxiv.org/abs/1101.3646), with norm factor Q+Q^(1/2)U+U^(17/7). All three terms are O(Q) in this U range. A dyadic interval decomposition supplies the maximal version at a logarithmic cost: use Cauchy–Schwarz over the up to O(log U) intervals in a prefix, then sum each level's interval estimates, whose total coefficient norm is O(U). Even squarefree coefficients split as twice an odd squarefree integer, extracting χ(2). Finally write n=d²a with a squarefree. For a fixed d the character factor χ(d²) has modulus one. Minkowski's inequality for the conductor L² norm and Σ_(d≤sqrt U) 1/d=O(log U) prove the displayed bound for all integers.

For dyadic U between Q^(δ/2) and Q^(1/3), Markov gives S_χ(U)≤U·Q^(−δ/16) for all characters of a prime outside the stated exceptional bound, after taking ε sufficiently small. One may include the endpoint Q^(1/3) and all dyadic scales below it; this dominates all intermediate prefixes up to an absolute factor. The loss δ/4 in the claimed exceptional exponent leaves room for the logarithms.

## Carry the bound into the primitive chart

Below sqrt(p) each primitive positive pair a,b with a+b≤T produces the distinct slopes ±b/a. Expand the coset indicator in characters; its principal part gives the stated exact count. Remove gcd by Möbius. At common divisor d the nonprincipal sum has size at most (T/d)S_χ(T/d), up to an absolute factor, because each inner b range is an interval. The same assertion holds for a wedge cut by two rays, and the sign condition separates into one copy on either side. Sum d≤Q^(δ/2) with the averaged-good-prime estimate; the remaining terms are bounded by T²Σ_(d>Q^(δ/2))d^(−2). This proves the result when T≤Q^(1/3). For larger T Euler's individual Burgess argument applies with a fixed positive margin, for instance δ'=1/24. The Burgess saving can be taken at least Q^(−δ/16) for the stated range of δ: use the r=6 Burgess bound, whose gain at exponent T≥p^(1/3)+o(1) is 1/144, or use the stronger r=4 bound, whose gain is 1/192. If needed, take the better r=6 and r=5 bounds; uniformly one can instead weaken the exponent in the main estimate to min(δ/16,1/200), avoiding endpoint-log losses. Only power saving, not the particular exponent, is relevant here.

The arithmetic gain comes from averaging away atypical character intervals before projecting to the lattice; it does not strengthen the per-prime Burgess theorem.
