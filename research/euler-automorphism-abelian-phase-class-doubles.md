# Two-rank commutator length after an abelian automorphism-tower phase

For a hypothetical abelian phase with distinct cyclic 2-exponents, the [rank-six obstruction](https://github.com/eliottcassidy2000/math/blob/45f86e3b00d3ca12cd6244981e468bdccf1a7c54/research/automorphism-loop-abelian-phase-rank-six.md) gives r≥6. The class bound can be strengthened using the same shear twice: for
```
A = ⊕_{i=1}^r C_(2^a_i),  a_1<...<a_r,  r≥2,
```
one has `cl(Aut(A)) ≥ 2r−2`. In particular a hypothetical loop with an abelian phase has at least **ten steps** to the next abelian phase. This does not change the rank-six lower bound or address all-nonabelian loops.

Write each generator as e_i. Let U_i send e_(i+1) to e_i, vanishing elsewhere. The unit 1+U_i is the upper shear. Consecutive commutators, using [x,y]=xyx⁻¹y⁻¹, give X=1+U with U(e_r)=e_1, lying in the (r−1)st lower central term. At each turn the reverse composite vanishes, so the commutator is exactly 1 plus the nonzero forward composite.

Now let V_i send e_i to 2^(a_(i+1)−a_i)e_(i+1), vanishing elsewhere. Taking the consecutive lower shears in reverse order gives Y=1+V with V(e_1)=2^(a_r−a_1)e_r, also in the (r−1)st lower central term. The coefficients multiply to the indicated power of two, which is nonzero on the last factor. These two deep shears do not commute: UV kills e_r, whereas VU sends e_r to 2^(a_r−a_1)e_r, which is nonzero because a_1≥1. Thus [X,Y] is a nonidentity element of γ_(2r−2)(Aut(A)), by the standard lower central commutator inclusion. All calculations are on the actual finite group, not just on its mod-two quotient (which would erase the lower shear entirely).

The successor of an abelian phase in a nilpotent loop must therefore have class at least 2r−2, and each later step can lose at most one because the inner subgroup is G/Z(G). An abelian phase has class one, giving distance at least 2r−2 from the starting abelian phase. The earlier separate dihedral lower bound from the exponent a_(r−1) still applies, so the combined bound is max(2r−2,a_(r−1)).
