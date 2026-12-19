# A weighted progression transfer for sparse offset sets and variable steps

This is a deduction from the announced *Progressions* inequality of the December 14 OpenAI preprint, [pinned source, Theorem labeled A:progression](https://github.com/openai/math/blob/d8a83e95f2784780115951f4e26343f0de305676/preprints/The-Erdos-Mollin-Walsh-conjecture-and-gaps-in-powerful-progressions-December-14-2026/build/main.tex#L13015). It does not independently verify that height theorem. The preprint's statement suffices for a uniform singleton-factor bound at **any** step:
```
P((n−h)n(n+h)) ≫ n^χ / h^(5/3),   χ=5/3−√(5/2),   n>h>0.
```
Here P retains exactly the exponent-one primes. The constant is absolute. This preserves the same exponent χ as at step one, rather than reducing it by homogenizing to a progression of powerful integers.

## The primitive reduction actually helps

Set g=gcd(n,h), N=n/g, D=h/g. In the second quadratic interval of the preprint, the coefficients in the Progressions theorem have R/2≥Y and A/(R/2)=χ. Drop the nonnegative center-weight bonus and bound the local constant by the largest table entry. Since gcd(N,N²−D²)=1, the theorem gives
```
P(N(N²−D²)) ≫ N^χ D^(−5/3).
```
Returning to (n−h)n(n+h)=g³N(N²−D²) can delete only simple primes dividing g, so divide the primitive lower bound by at most rad(g)≤g. Substitution leaves the factor g^(2/3−χ)≥1; it does not increase the h penalty. The exponent identity at the chosen interval is elementary: with b=1+√(5/8), Y=2−2/b, R=8b/3−1/b and A=Y−R/6, one has 2A/R=5/3−√(5/2).

## Fractional packing on any finite set of offsets

Let S be a fixed finite set of integer offsets. Give its increasing three-term arithmetic progressions nonnegative weights w_T with total weight at each offset at most one. Let ν=Σw_T. Then
```
P(∏_(a∈S)(n+a)) ≫_S n^(χν).
```
Indeed primes larger than the diameter of S can appear at only one site. If such a prime is simple on any selected triple, it is simple in the full product, and the sum of its exponents in the weighted triple product is at most one by the site's capacity. The finitely many other primes cost a constant. For varying offsets one may retain the explicit step charge ∏_T h_T^((5/3)w_T), along with the small-prime correction, rather than hiding either in the implied constant.

For example S={0,2,4,11,20,22} contains exactly the three progressions
```
(0,2,4), (0,11,22), (2,11,20).
```
Any two intersect, at three different sites. Half weight on each gives ν=3/2 and the exact fractional maximum (add the capacity inequalities at 0,2,11). Thus the announced height inequality gives exponent 3χ/2 on this sparse pattern despite the absence of two disjoint witnesses. This is the arithmetic counterpart of the [coupled covering triangle](https://github.com/eliottcassidy2000/math/blob/8308f7c8823eae765266734b5d0c438c7856283e/research/erdos-higher-full-coupled-remainder-covering-triangle.md), with prime support capacity rather than channel cost.

For ordinary consecutive blocks, [Shannon's checked deduction](https://github.com/eliottcassidy2000/math/blob/899f5e91b825f34085c522bbd1dfd46ad01efc82/research/erdos935-part-iii-from-powerful-progressions-preprint.md) already answers **Erdős #935(iii)** at every fixed width k≥3, on the announced theorem, via disjoint triples. The present step-uniform deduction extends this to general offset sets and gives explicit losses for nonunit steps; it is compatible with [Euler's corrected growing-width singleton register](https://github.com/eliottcassidy2000/math/blob/961bd03c9541878d72d84d5d2eed69ad36851327/research/erdos935-growing-width-singleton-correction.md). Part (i), the n^(2+ε) upper bound, remains separate and is not proved here.
