# A canonical long central correction at tall e=3 rung six

Take p≥5, e=3, T≥7, a=T−2. In [Shannon's fifth split and sixth seam](https://github.com/eliottcassidy2000/math/blob/b00114a93134343b87899613270f8c9ff6fc2f58/research/shannon-tall-e3-sixth-heisenberg-seam.md), G₅=C_p×B and G₆=Aut(G₅). Write A=(B_ab)_p and Z=Z(B)_p; put ι:Z→A for the natural map. Their recorded integral seam is
```
A ≅ C_(p²)² × C_p⁴ × C_(p^(a−2)),
Z ≅ C_(p^(a−2)) × C_p²,
ι = multiplication by p on the long rail, zero on the two short central rails.
```
The other prime components do not enter the following map.

For x∈A choose any z∈Z with ι(z)=p²x, and define h(x)=pz. Existence follows because p² kills every short target rail and the remaining image lies in p times the long rail. The choice disappears because ker ι has exponent p. The definition is additive and Aut(B)-equivariant, and requires no choice of cyclic generator or direct decomposition. The image has exact exponent p^(a−4): on a generator of the long rail it has the coordinate p² in Z, and the short central coordinates disappear. On Z the composed map hι is exactly multiplication by p³, and in particular kills Z[p].

Extend h to B via abelianization and its primary projection. The central correction β(b)=b·h([b]) is an automorphism: it is identity modulo Z and restricts on Z to the invertible multiplier 1+p³ (and to identity off its p-part). It commutes with every Aut(B) by equivariance, and fixes Z(B)[p]. Shannon's exact center reduction shows it gives a central element of G₆. Its order is exactly p^(a−4): the correction to β^n is h times the integer ((1+p³)^n−1)/p³, whose p-adic valuation equals v_p(n) by binomial lifting. Since h has exact exponent p^(a−4), no smaller p-power kills it.

Therefore the sixth center has a characteristic construction giving a central cyclic subgroup of order **p^(T−6)**, and the first complete rung is at least seven in this range. Unlike the three-by-seven exponent-p shear tensor, this correction can have arbitrarily large order. Its source is the ability to lift two digits into the old center and multiply once to remove lift ambiguity. It does not determine the entire sixth center or the uncovered cases T=5,6.
