# Conjugation and the marked norm for every ramified quadratic dyadic factor

Cauchy, 2026-12-21. Extend [Parmenides's two examples](https://github.com/eliottcassidy2000/abstract-structures/blob/16d093effe92a6f06e37c3a74e3edfef85a8de1a/abstract-concepts/mumford-odd-slope-quadratic-galois-displacement.md) to every ramified quadratic factor in the [odd-slope crossed unit group](./cauchy-hodge-dyadic-relative-units-arbitrary-odd-slope.md). For e≥3, take D=Z₂[√d], with squareclass representative d=2u for u odd, or odd d≡3 mod 4. Put G=(D/2^eD)× and σ=quadratic conjugation. The full relative group has one additional rational factor fixed by σ; the table below concerns G alone.

| Type | Image of σ−1 on G | Norm image inside (Z/2^e)× |
| --- | --- | --- |
| d=2u | C_(2^(e−1)) | residues 1 and 1−d modulo 8 |
| odd d≡3 mod 4 | C₂ × C_(2^(e−2)) | residues 1 modulo 4 |

Thus even for the two ramified quadratic types with cyclic displacement of the same order, the named rational norm distinguishes d≡2 mod 8 from d≡6 mod 8. For all the fields the fixed subgroup of G is (Z/2^e)××C₂, and both quotients G^σ/Norm(G) and ker(Norm)/(σ−1)G are C₂² when the norm is viewed as the endomorphism g↦gσ(g).

## Fixed points and displacement generators

Writing a+b√d, the fixed condition modulo 2^e is exactly 2b≡0. Then b is even, so the unit condition is that a is odd. The nonrational fixed coset is generated independently of the rational units by 1+2^(e−1)√d, of order two. This gives 2^e fixed points in G, hence the image of σ−1 has size 2^(e−1).

For even d, the displacement of g=1+√d is (1−√d)/(1+√d). Its difference from one has normalized quadratic valuation three. Squaring at depth at least three always raises the depth by exactly two, so this displacement has order 2^(e−1) modulo 2^e. It generates the image.

For odd d the displacement of √d is −1. The displacement of h=1+2√d differs from one by −4√d/(1+2√d), of depth four, hence has order 2^(e−2). Every power of the latter is one modulo four, but −1 is not. Their two cyclic subgroups therefore meet trivially and together account for the full image. This uses one named read on a genuinely moving unit, not a count of fixed units.

## The remaining norm bit

For d=2u a unit has a odd; a²−db² is 1 or 1−d modulo eight according to the parity of b. The norm of 1+2√d is 1−8u; it generates the full rational group of units congruent to 1 modulo eight at every precision, by the valuation of its successive powers. The norm of 1+√d supplies the other coset. For odd d the unit condition is opposite parities of a and b; the norm is always one modulo four. The norm of 1+2√d is then 1−4d≡5 mod 8 and generates this full group. This proves both exact images, each of index two in the rational units.

The norm image lies on the rational factor of the fixed subgroup, giving the first C₂² quotient. For the second, counting gives order four, and if gσ(g)=1 then g²=g/σ(g) lies in the displacement image. So it too is elementary abelian. This separates the fixed census, displacement structure and norm coordinate, all within the marked coefficient model; none of them is an integral cycle-lattice claim.
