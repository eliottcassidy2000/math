# Common Fermat traces at adjacent rungs have a fourth-root sieve

The [single-rung primitive trace sieve](https://github.com/eliottcassidy2000/math/blob/b18eef86b1013e6c748f6584ca4dd1f04f11f750/research/heraclitus-fermat-primitive-trace-singular-prime-power-sieve.md) permits O(H^1/2) traces in any interval of length H≥2. For a *common* trace at adjacent rungs, in the same depth r, the bound is
```
O(H^(1/4) exp(S_M/2))   with   S_M = Σ_(ell | 2^M−1) log(ell)/ell,
```
the sum over odd primes and M=2^n. In particular it is O(√M H^1/4), with absolute constants independent of the marked depth. It is an upper bound on joint candidates, not a claim that any factor or a shared trace exists.

Let z=2^(2r−2), 1≤2r≤M. The two necessary integer square tests at the same trace q are
```
zq²+q−2^(M−2r),        zq²+q−2^(2M−2r).
```
For an odd prime ell their leading terms are nonzero squares. Their discriminants are F_n and F_(n+1) respectively, and when ell ∤ 2^M−1 the quadratics cannot share a root: their difference is a nonzero constant. Thus outside primes dividing F_n F_(n+1)(2^M−1), both are squarefree and their product is squarefree. Expanding the product of the two quadratic-residue indicators gives ell/4 + O(√ell) allowed residues, with an O(1) correction for zeros. The one-factor sums are −1, and the product sum is O(√ell) by [Weil's character-sum bound](https://pmc.ncbi.nlm.nih.gov/articles/PMC1079093/). All implied constants are absolute (polynomial degrees are at most four).

At a prime dividing 2^M−1 the two tests **coincide** and their discriminants are both 2 modulo ell, so that one square test remains and accepts ell/2+O(1) residues. Retaining those primes instead of dropping them removes only two units of sieve density, rather than four. Discard primes dividing the two Fermat numbers; this costs O(1) in the relevant log-prime reciprocal sum by the order-of-2 argument in the single-rung note. For primes ≤Q, after omitting a fixed small-prime set to bound reciprocals, the sum of log(ell) divided by the number of allowed residues is at least 4 log Q−2S_M−O(1). The error from reciprocal expansion is bounded by Σ log(ell)/ell^(3/2). Apply [Gallagher's larger sieve](https://www.impan.pl/en/publishing-house/journals-and-series/acta-arithmetica/all/18/0/97714/a-larger-sieve) with Q a sufficiently large absolute constant times exp(S_M/2) H^(1/4). Its denominator is now bounded below and the numerator is O(Q). Finally split S_M at M (M≥2): the small part is ≤log M+O(1) by Mertens, and the large part is ≤log(2^M−1)/M<log 2. This yields the simpler bound.

The two tests are in the same trace parameter and depth; separate traces at two rungs or a union over independent depths do not obey this bound. In particular it does not prove every later Fermat number composite.
