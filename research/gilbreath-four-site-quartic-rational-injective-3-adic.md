# Four exact apex moments suffice over Q, while R needs five

For a four-site increasing shape anchored at 0, let its formal apex give the signed power moments, with sign chosen by the first nonzero moment. **The sharp worst-case number of moments is four over Q and five over R**, with no origin-sign bit supplied. This is an exact jet statement, not four unshifted eta samples or a bound on the prime-2 wall.

[The marked theorem](https://github.com/eliottcassidy2000/math/blob/20e53930fc6d99404e62a8ada1c5295cf2a70acc/research/gilbreath-four-site-four-moments-and-origin-sign.md) handles equal origin signs and symmetric-versus-symmetric pairs. [The cross-stencil exclusion](https://github.com/eliottcassidy2000/math/blob/cc73f0fa09b7e42891c98e3599b310e0ef0027a7/research/gilbreath-four-site-quartic-real-collision-cross-stencil-exclusion.md) handles the remaining mixed types. The following local theorem removes the final opposite alternating case over Q. [The integer cubic alias and real five-moment theorem](https://github.com/eliottcassidy2000/math/blob/078adff83649952d1cb6e08bb5a3431b1c474e5e/research/gilbreath-four-site-apex-jet-degree-five-injective.md) give the other bounds together with the [real quartic collisions](https://github.com/eliottcassidy2000/math/blob/b67e7a6603cb143a6550d7d02c3ef3525006d160/research/gilbreath-four-site-quartic-collisions-nonzero-linear-real.md).

## Local theorem over Q₃

Write the only outstanding case, two alternating stencils with opposing signs, as
```
3Δ_j + c^j+w^j=0,       Δ_j=a^j+u^j−b^j−v^j,  j=1,2,3,4.
```
Here the real shapes would be (0,a,b,c) and (0,u,v,w). I prove any Q₃ solution has c=w=0 (and then the unordered pairs {a,u} and {b,v} agree by moments 1 and 2).

Scale a putative nontrivial solution into Z₃ with at least one of the six entries a unit. The second equation mod 3 gives 3|c,w, since −1 is nonsquare mod 3. Let k=min(v₃(c),v₃(w))≥1 and allow v₃(0)=∞. Thus v₃(Δ₂)=2k−1 exactly, while v₃(Δ₄)≥4k−1. Since Δ₃≡Δ₁ mod 3 and Δ₃ is divisible by 3, the first two differences vanish mod 3. The unordered pairs (a,u) and (b,v) therefore agree modulo 3 by their sum and sum of squares. At least one entry on each side is a unit.

**Case 1: both in each pair are units.** Put t=(a+u+b+v)/2, d=Δ₁/2, z=(a²+u²+b²+v²)/2, h=Δ₂/2, and C=c²−cw+w². Let B=z−t²; mod 3 this is −2au, so it is a unit. For a two-element list with sum s and square sum q, the cubic and quartic power sums are (3sq−s³)/2 and (q²+2s²q−s⁴)/2, respectively. Substitution of (s,q)=(t±d,z±h) and Δ₃=CΔ₁ gives
```
d K = −3t h,     K=3B−d²−2C,
Δ₄ = 2h(z+t²+d²) + 4td(B−d²).
```
As 3|d and 9|C, K/3≡B mod 3 is a unit. Since h≠0, substitute d/h=−t/(K/3) into the second identity. Reduction mod 3 gives Δ₄/(2h)≡z+t²−2t²=B≠0. This forces v₃(Δ₄)=2k−1, contradicting v₃(Δ₄)≥4k−1.

**Case 2: exactly one unit per pair.** Rename paired entries so a,b are the units with a≡b mod 3, and u,v are the nonunits; only the pair grouping matters. Set r=min(v₃(u),v₃(v)), and L=v₃(u²−v²). If both u,v are zero or u²=v², the quartic equation forces v₃(a−b)≥4k−1, contradicting the quadratic valuation. Otherwise r,L are finite and r≥1. The factor a³+a²b+ab²+b³ is a unit, and v₃(u²+v²)=2r. The quartic equation implies
```
v₃(a−b) ≥ min(4k−1,L+2r).
```
Comparing this bound to v₃(Δ₂)=2k−1 shows L=2k−1: if L were smaller, only u²−v² could have that smaller valuation; if larger, both parts of Δ₂ would be too divisible. Thus r≤k−1, v₃(a−b)≥2k−1+2r, and u,v both have valuation r (otherwise L=2r is even). Of v₃(u−v) and v₃(u+v), one is r and the other is 2k−1−r. Let J=v₃(u−v). The linear equation gives v₃(Δ₁)=J, since the unit-pair difference has strictly larger valuation. The cubic equation requires v₃(Δ₃)=v₃(CΔ₁)≥2k+J.

- If u/3ʳ≡−v/3ʳ mod 3, then J=r and v₃(u³−v³)=3r<2k+J.
- If u/3ʳ≡v/3ʳ mod 3, then J=2k−1−r. Use u²+uv+v²=(u−v)²+3uv to get v₃(u³−v³)=J+2r+1=2k+r<2k+J.

In either branch the unit contribution cannot cancel this cubic: a²+ab+b²=(a−b)²+3ab has valuation one, hence v₃(a³−b³)≥2k+2r, strictly above either nonunit cubic valuation. Contradiction.


## Finite precision form

The same proof gives a short veto for primitive integral proposals. If at least one of the six entries is a 3-adic unit, the four equations cannot all hold even modulo 3^(4k), with k=min(v₃(c),v₃(w)) finite and positive. Dividing the residuals by 3 gives the displayed cubic and quartic identities modulo 3^(4k−1), which preserves the quadratic valuation 2k−1. In the first case the division by 3h loses just 2k digits, leaving at least one. In the second, the decisive cubic terms have valuations at most 2k+r≤3k−1 (or 3r when the signs oppose); these are strictly below 4k−1. The contradiction therefore does not depend on exact identities beyond those digits. The obstruction separates a real deformation from rational realizability without a real sign-chamber restriction in the local argument.
