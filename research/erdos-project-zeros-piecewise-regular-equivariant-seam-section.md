# The finite-field seam repair can be piecewise rational of bounded degree

**PROVED** in the linear fixed-line comparison model. Let a finite group G act linearly over a field K, let L⊂V be a one-dimensional pointwise fixed subspace, and put Q=V/L. The following are equivalent:

1. V(K)→Q(K) has a G-equivariant section as sets.
2. Over K there is a finite G-equivariant constructible partition of Q into pieces on each of which the section is a regular map, with one explicit rational formula per stabilizer stratum and piece.

The statement of (2) means regular on each reduced locally closed stratum, with formulas compatible under group transports of strata. It does not give a global regular map or extend naturally to nilpotents. The equivalence thus places an intermediate result between the [simultaneous finite-field set section and infinitesimal obstruction](https://github.com/eliottcassidy2000/math/blob/89e5bf5cda44ca5e08faaf8d2ae08a639b70872f/research/project-zeros-frobenius-compatible-set-repair-not-infinitesimal.md). For the 13-vertex F₃ example it replaces choice of representatives by a finite algebraic recipe.

## Orbit interpolation without dividing by the group order

A group element fixes every lift of each geometric quotient point it fixes. Indeed its induced fiber translation is a K-linear map from the fixed subspace of Q to L, independent of the chosen lift because L is fixed. By (1) this map vanishes on all K-points of that subspace; it therefore vanishes identically and after every field extension. Fix any K-linear section ℓ with no equivariance requirement.

Stratify by the exact stabilizer H of q (a linear fixed locus minus finitely many larger linear fixed loci). Let n=[G:H]. In a fixed ordering of coordinate monomials of degree at most n−1, choose the first m with
```
D_m(q) = sum_{g∈G/H} m(gq) ≠ 0.
```
There is always such an m: for each of the n−1 orbit points other than q, choose some coordinate in which it differs from q, subtract the other point's value in that coordinate, and multiply these linear factors. After dividing by the resulting value at q, the polynomial is 1 at q and 0 at every other orbit point. Expanding in monomials over the residue field of a geometric point shows at least one monomial orbit sum is nonzero. This argument makes no assumption about the characteristic or division by n.

On that piece set
```
s(q) = [sum_{g∈G/H} m(gq) g^(−1) ℓ(gq)] / D_m(q).
```
Every summand vector belongs, before scalar multiplication, to the lift fiber over q. Replacing a left-coset representative g by gh with h∈H changes that vector by the action of h^(−1), which is trivial on the whole fiber. The sum therefore descends to the specified cosets, and its quotient is D_m(q)q. If q is replaced by kq, the summands are reindexed by gk and the numerator is multiplied by k in the representation. The denominator and the selection of m are invariant because they use the actual orbit, so this prescription is equivariant. The chart is regular where D_m≠0 and earlier D's vanish. Its numerator has degree at most n and its denominator at most n−1 on the stabilizer stratum. All formulas are over K; over F_p they commute with Frobenius automatically. Finally, (2) plainly implies (1).

## The 13-vertex consequence and the actual boundary

In the F₃² example each orbit has size 1,3, or 9, so the resulting charts use degree at most 9 in the numerators and 8 in the denominators. At a fixed point, the rule reduces to ℓ and is equivariant because every lift there is fixed. This does not remove the necessity of switching charts near a fixed point: if any equivariant regular section were defined on an invariant open neighborhood of the origin, differentiating there would give the forbidden equivariant linear splitting. The piecewise recipe isolates what the finite-field test can see: reduced strata and orbit separation. It still cannot provide compatibility in the two first-order directions. This is an elementary finite representation statement, not a construction of arithmetic Frobenius or a shtuka.
