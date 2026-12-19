# Joint Pollock target fibers at arbitrary center ratios

Extend [the joint 7-adic target obstruction](https://github.com/eliottcassidy2000/math/blob/6cd994b34d162cbfa69dc061c33a5fa7a14860b6/research/littlewood-pollock-simultaneous-solid-target-congruences.md#exact-higher-digit-obstruction-at-7) from ratio 1:3 to arbitrary fixed 1:k. There are two different higher-digit tails: odd discriminant depth gives a full tail, while even depth retains one cubic residue test forever.

Use shared indices a±x,ka±y,c, and make the weighted norm x²+k y² vanish at the tested precision. For the unscaled octahedral and tetrahedral targets O,T, let w=O−4T. This is the total index sum, hence c=w−2(k+1)a. Let D=k²+3k+1 and E=k²−k+1. Then
```
6T = w³−w − 6(k+1)(D a³−2(k+1)w a²+w²a).
```
At any prime p≥5 not dividing (k+1)D, translations of a and an affine unit change of the first target reduce the fiber to
```
f(z)=z³+B z,   B=−E w²/(3D²).
```
Indeed the translation is a=z+2(k+1)w/(3D). The target transformation preserves the joint counting measure once w is marked.

If w=0, this is the cube image. Otherwise write e=v_p(E), h=v_p(w), s=e+2h and B=p^s u with u a unit. For i=v_p(z) with 2i<s, output valuation is 3i and the leading digit must be a nonzero cube. Every such unit class lifts by dividing and using the unit derivative of the cubic. At 2i>s the output valuation is s+i with arbitrary leading digit, by a unit linear lift.

* If s=2r+1, the image is zero, the cube-digit shells of valuations 0,3,…,3r, and the entire ball p^(3r+2) Z_p.
* If s=2r, the low shells are 0,3,…,3(r−1); the remaining ball is scaled by p^(3r), and the divided output must lie modulo p in the image of z³+u z. This is the only further test: every residue hit has a simple preimage. If a preimage z0 is critical, then z0≠0 and the other preimage −2z0 is simple, with derivative 9z0². The simple preimage lifts. This includes residue zero.

For a joint-density formula let q=p^(−3), b=(p−1)/(p·gcd(3,p−1)), and L=b/(1−q). Put C=b+p^(−2) if e is odd and C=(2p+χ_p(−3))/(3p) if e is even; the latter is the nondegenerate cubic image proportion from the collision-conic count in the source. At fixed h the fiber proportion is L+(C−L)q^(h+floor(e/2)), by the disjoint valuation shells. Uniform w has Pr(v_p(w)=h)=(1−1/p)p^(−h), so the limiting joint proportion is
```
L + (C−L) q^floor(e/2) (1−1/p)/(1−p^(−4)).
```
For k=3 at p=7 it recovers 91/300. At k=31, E=7²·19 and D=1055. For unit w the tail at valuation ≥3 is divided by 7³, and the residue read is the image of z³−z multiplied by w³, namely w³ times {0,1,3,4,6}. Thus the tail is not full: in particular it excludes the leading digits 2w³ and 5w³ at valuation 3. The joint image proportion is 151/525.

This is a local obstruction for shared indices with the norm constrained to vanish at the modulus. It does not imply an obstruction for either solid separately, or at primes dividing (k+1)D, where the normalized cubic calculation does not apply.
