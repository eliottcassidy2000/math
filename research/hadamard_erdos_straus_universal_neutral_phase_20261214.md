# A universal blind phase for finite Erdős–Straus port banks

The [96.4459262% fixed-bank certificate](https://github.com/eliottcassidy2000/each-problem/blob/a5c0c274ceaa988d18111d1d62ae514c0220497e/erdos-242/five-ports-independent-probes-after-shared-phase.md) extends coverage by sharing the exact residue read. Here is a limitation in the opposite direction: *one* common neutral phase defeats every finite bank of these known-factor certificates, even if composite ports are included.

**Theorem.** Let M be any finite set of positive integers m≡3 mod 4, with first denominator x_m=(p+m)/4, and let S be any finite set of inspected primes. There is a progression p≡1 mod L inside p≡1 mod 840 on which every inspected factor at every row is Jacobi +1 modulo that row's m and the remaining cofactor has Jacobi +1 as well. The same remains true if exact valuations are read. Moreover, conditional on the [prime-tuples conjecture](https://www.cambridge.org/core/services/aop-cambridge-core/content/view/B49458BB98CB2D9C93ACF3EB4EAB91FDE73F/S0010437X16007296a.pdf), there are infinitely many actual primes on this progression for which **every one** of the given rows fails.

## Proof

For each m put c_m=(m+1)/4 and take L a multiple of 840, all m(m+1), all inspected primes and any additional prescribed finite modulus. For p=1+Ln we have
[
x_m=c_m T_m(n),\qquad T_m(n)=1+\frac{L}{m+1}n,\qquad T_m(n)\equiv1\pmod m .
]
If reading exact valuations, enlarge L so that v_ell(L)>v_ell(m+1) for every inspected prime ell and every m; then T_m(n)≡1 mod ell and the inspected valuations are exactly those of c_m.

Every prime factor ell of c_m has Jacobi symbol +1 mod m. For odd ell, m≡−1 mod ell and generalized quadratic reciprocity gives
[
(\ell/m)=(-1)^{(\ell-1)/2}(m/\ell)=(-1)^{(\ell-1)/2}(-1/\ell)=1.
]
If ell=2, then m≡7 mod 8, giving the same conclusion by the supplementary law. Also the Jacobi symbol of every x_m and of p is +1, so removing the inspected factors leaves a Jacobi-positive cofactor.

This proves a limitation of certificates that only test forced factors and the cofactor's residue: the observed cofactor can, in that model, be one unseen factor with Jacobi +1. It does **not** conclude that actual uninspected factors are all positive. To produce actual simultaneous row failures, apply the stated conjecture to the distinct linear forms p(n)=1+Ln and all T_m(n). They are admissible because n=0 gives 1 in every form. For each resulting prime tuple, all prime factors of x_m are Jacobi +1 for their own m. So the divisor quotient set cannot contain −1 or −p, both of symbol −1. The [fixed-row divisor factorization](https://github.com/eliottcassidy2000/math/commit/9d1faba6ab707169931cfb3619736803634d3efb) works verbatim for composite m as long as p and x_m are units mod m, which they are here, and for large p one has p∤x_m. Thus every prescribed row fails. This does not make p a counterexample to Erdős–Straus: denominators outside the bank are free.

## An actual five-port miss

At p=1,748,041 the five standard port denominators for m=11,23,47,59,83 have these prime factorizations, respectively:
```
3²·59·823
2³·3·131·139
2·3³·8093
3·5²·5827
3²·7²·991
```
Every listed factor is a quadratic residue in its own row, and p≡4x_m mod m is also a square. Trial division checks primality and direct reduction checks the symbols. The different port m=71 succeeds:
[
\frac4{1748041}=\frac1{437028}+\frac1{10760940396}+\frac1{97975672070481}.
]
The example verifies a fixed-bank miss unconditionally. Infinitely many simultaneous misses for an arbitrary bank are the conditional part.
