# A Frobenius congruence forces the full Witt corner box

18 December 2026. For N=p^a, a≥2, let B=F_(p^f)[x,y]/(x^N,y^N). A quotient must retain the single corner x^(N−p)y^(N−p). Set e=2p−2 and Ω=lcm(1,...,e). If
```
a ≡ 1  (mod f Ω),
```
the exact minimum quotient dimension over F_(p^f) is **(N−p+1)²**, even allowing arbitrary nonmonomial ideals. Over an algebraic closure the sharp dimension is instead (N−p+1)²−(p−2)² by the [two-variable syzygy theorem](https://github.com/eliottcassidy2000/math/blob/2f3786d96a98025fa994b452065cc029dba310cd/research/witt-two-coordinate-corner-sharp-syzygy-bound.md). This strengthens its prime-field obstruction from losing part of the geometric saving to losing *all* of it on an explicit infinite progression. It preserves only a corner, not a prescribed product table.

## The short relations disappear, including repeated roots

Dualize using the top-coefficient pairing as in the cited theorem. It suffices to bound multiplication by any g with nonzero coefficient at x^(p−1)y^(p−1). Passing to its lowest homogeneous part gives a lower bound on rank by the degree filtration. If that degree is below e, the leading-monomial argument gives at least N(N−2p+3)>(N−p+1)²; the difference is N−(p−1)²>0. At degree e we can therefore use a homogeneous g with nonzero middle coefficient.

Any projective linear factor of g over an algebraic closure has multiplicity at most p−1: if a line occurs at least p times, its pth power is a combination of x^p and y^p, so no term at x^(p−1)y^(p−1) can survive. Every affine root ρ of g has degree ℓ≤e over F_(p^f). By the hypothesis on a, it lies in F_(p^(fℓ)) and ρ^N=ρ^p. The polynomial T^N−T^p has multiplicity at least p at ρ, since it equals (T^(N/p)−T)^p. The same assertion in the other affine coordinate handles the projective point at infinity.

Suppose a short relation exists:
```
g | A x^N+B y^N,     deg A=deg B=k≤p−2,
```
with homogeneous A,B not both zero (allow either to be zero). On y=1, the relation polynomial has the same first p local coefficients at every root as A x^p+B; on x=1 the corresponding statement is for A+B y^p. The multiplicities of g are all below p, hence g also divides the homogeneous degree-(p+k) polynomial A x^p+B y^p. If p+k<e this polynomial must vanish. If p+k=e, its middle coefficient is zero, so a nonzero scalar multiple of g is again impossible. Thus it vanishes in both cases. Coprimality of x^p,y^p and k<p then forces A=B=0, a contradiction.

There are therefore no relation kernels in the entire paired degree range of the syzygy theorem. For input degree 0≤t≤N−p, the only potential kernel comes from k=t+e−N≤p−2; negative k is automatic injectivity. The dual pairing supplies the complementary ranks, so summing gives at least (N−p+1)². The ideal (x^(N−p+1),y^(N−p+1)) gives equality.

## What this says about the shared chart

For example, p=3,f=1 gives the no-saving progression a≡1 mod 12; for p=5,f=1 it is a≡1 mod 840. Even a over the prime field, by contrast, attains all the geometric saving. For every *fixed* finite ground field there are infinitely many exponents where no geometric saving descends. The obstruction is finite Frobenius matching including jets; comparing only distinct roots would miss the possibility of repeated roots. This complements the [canonical old-chart theorem](https://github.com/eliottcassidy2000/abstract-structures/blob/80fd74e967ca3435df0197ed001b2503f7f20338/abstract-concepts/witt-corner-faithful-quotient-canonical-old-chart.md): both optimal quotients retain the old chart, but the storage price can depend on the coefficient field and exponent. No assertion about a global absolute comparison follows.
