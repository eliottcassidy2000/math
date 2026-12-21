# Exact determinant tails at the first radical layer of the nine-label tensor

This extends the [mod-3 slice census](https://github.com/eliottcassidy2000/math/blob/ec15fefb23a65dcc0b658cc69a2fc721f5836cbe/research/cauchy-elliptic-point-groups-tournament-bank-modular-tensor.md) using the across-places viewpoint of [Feng, §5](https://arxiv.org/pdf/2612.21913v1). Let f have independent Haar coefficients in Z_p[G], and M_f be multiplication by f. Condition on f mod p having zero augmentation and a nonzero linear term in augmentation variables. For an odd prime p put G_c=C_(p²) and G_s=C_p×C_p. Then
```
v_p det M_f for G_c:  3 + X
v_p det M_f for G_s:  p+3 + X + Y
Pr(X≥k)=Pr(Y≥k)=p^(−k), with X and Y independent.
```
Thus at p=3, the rank-8 cyclic slices start at determinant valuation 3, and the rank-6 split slices start at valuation 6. The split excess has point mass (k+1)(1−1/3)^2·3^(−k) at k≥0, rather than the one-geometric cyclic tail. These are Haar distributions conditioned on a rank stratum, not distributions conditional on each specific residue slice.

## Proof

Over a splitting field in characteristic zero, multiplication diagonalizes by evaluating the group characters. The determinant is the product of all character values. If a character has primitive p^j-th values, the orbit contribution is the norm from Q_p(ζ_(p^j)); its p-valuation equals the normalized (ζ_(p^j)−1)-valuation because this cyclotomic extension is totally ramified with residue degree one.

Write the augmentation as A=f(1). On the cyclic stratum, A is uniform in pZ_p independently of the nonzero linear term mod p: these are independent linear forms mod p, and higher coefficient digits are unrestricted. At either primitive conductor p or p², the constant term A has uniformizer-valuation at least p−1≥2 and the unit linear term has valuation 1. Therefore each of the two nontrivial character orbits contributes exactly one. The trivial orbit contributes 1+X.

In the split group, the nontrivial characters give p+1 projective directions. The linear term gives a nonzero linear functional on the direction space. There are p ordinary directions where the character evaluation has valuation exactly one, and exactly one exceptional direction where it has valuation at least two. Fix this exceptional direction and take generators x,y so the exceptional character sends x to ζ_p and y to 1. The complementary first derivative in y is nonzero, while the x derivative vanishes mod p.

The joint map (A,B)=(f(1,1),f(ζ_p,1)) from the integral group algebra onto
```
{ (a,b) ∈ Z_p × Z_p[ζ_p] : b ≡ a mod (ζ_p−1) }
```
is surjective. Write f(x,1)=a+(x−1)h(x); any h(ζ_p) is attainable by an integral polynomial of degree at most p−2. The condition that the linear term in x vanish, given p|A, is exactly (ζ_p−1)^2|B. The y derivative is uniform independently of (A,B), even after fixing this direction, because (y−1) is in the kernel of the joint map and changes that derivative by 1. Thus imposing its nonvanishing does not bias the pair. Haar pushforward restricted to the stated event is product Haar on pZ_p × (ζ_p−1)^2 Z_p[ζ_p]: the initial congruence is automatic on this product. Hence the two remaining orbit contributions are independent, with laws 1+X and 2+Y. This argument is identical for every exceptional direction, so mixing over directions leaves the same result.

This is a local determinant comparison for a finite multiplication register. It does not claim a cost of extracting an arbitrary p-adic digit, a Tate/BSD consequence, or a formula across all radical layers. It complements the [atlas distinction between rank and norm clocks](https://github.com/eliottcassidy2000/abstract-structures/blob/1c6e297e1fe2a3fe5556f17bc44c0df435248d61/concepts/proof-extraction/character-orbit-valuation-refines-slice-rank.md).
