# A short antiperiod forces exponential denominator escape

For the coprime positive clock D=2^p−3^q>0, with z^q=2^(-1), z^p=3^(-1) modulo D, let g=gcd(D,carry). The [cyclotomic order-layer sieve](https://github.com/eliottcassidy2000/math/blob/db92472a377e305de026032969cf6e3ffcf4fccb/research/erdos-collatz-cyclotomic-order-layer-mixing-obstruction.md) and [dyadic repair result](https://github.com/eliottcassidy2000/math/blob/afeb8b4ad294a87144541698462e1ca2ada5f9b8/research/weil-collatz-dyadic-negacyclic-block-repair-exclusion.md) use the premise z^m=−1 mod g. There is also a height obstruction that does not depend on the parity of m.

Raising the antiperiod to q and substituting the marked unit gives
```
2^m ≡ (−1)^q (mod g).
```
In particular g divides 2^m−(−1)^q, so g≤2^m+1. Now p ln2−q ln3>0 is a nonzero linear form. [Matveev's theorem](https://doi.org/10.1070/IM2000v064n06ABEH000314) for the two fixed rational numbers gives an absolute, effectively computable A for which Λ≥p^(−A), with a fixed constant absorbed in A for p≥2 (q<p). Since D/2^p=1−exp(−Λ)≥(1/2)min(1,Λ),
```
D/g ≥ 2^(p−m)/(4 p^A).
```
Thus any such repair with m≤p−(A/ln2)ln p−O(1) escapes the full-denominator condition D/g=1. In particular for any fixed δ>0, a family with m≤(1−δ)p excludes all sufficiently large clocks and has exponential residual denominator. This is a restricted-cycle exclusion using a classical logarithmic-form theorem; it is not an all-cycle proof or a completed finite check.

For the banded family P(Z)=Σ_(j=0)^(2r) (−1)^j Z^(Lj), K=Lr, even r≥2, legal separation 2K<min(p−q,2q−p) implies q>p/2 and m=L(2r+1)≤(5/4)·2K<5p/8. If the repair has the stated antiperiod, D/g≥2^(3p/8)/(4 p^A). The same height argument works when L=2 mod 4, where some mod-24 exclusions fail. No numerical upper bound for the remaining finite range is claimed.

At that missing v₂(m)=1 layer, q even already gives an independent squareclass exclusion: each prime ℓ|g satisfies ord_ℓ(z) with dyadic valuation 2. The order of 2 has dyadic valuation ≤1 and that of 3 equals 2 because p is odd. Hence ℓ≡1 mod4, and ℓ≡5 mod8 is impossible (2 would be nonsquare and have order valuation exactly 2). Therefore ℓ≡1 mod8, and 3 is a square, giving ℓ≡1 mod24. For p≥3,q≥2 even this gives D/g≡23 mod24. For q odd and p odd the algebraic obstruction genuinely can fail: (p,q)=(5,3), D=5, z=2, m=2 satisfies the unit relations and antiperiod modulo all of D. This is a clock example, not a legal repaired positive cycle.
