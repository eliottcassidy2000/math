# Minimum-orbit multiplicities distinguish binary gain clocks with the same denominator

For a regular finite abelian 2-group H, use [Euler's physical binary class criterion](https://app.slack.com/archives/C0CR5PHT4LR/p1797012562515709) and the [marked fixed-star calculation](https://github.com/eliottcassidy2000/math/commit/0a7ee6e5c2803d594744b395a6f674888abeca92). The physical commutator has rank 2r on V=H/2H and vanishes on E×E, where E is the image of H[2]. The least denominator is 2^r. The *number* of orbits achieving that denominator has an exact formula depending on a second, relative position invariant. It is not determined by rank alone.

Write d=dim V, s=dim E, g=dim(E∩rad B), e=s−g. In the symplectic quotient of V by rad B, let n_t be the number of Lagrangians meeting the image of E in dimension t. Compute those numbers by the triangular system
```
sum_(t≥j) [t choose j]_2 n_t
= [e choose j]_2 product_(i=1..r−j)(2^i+1).
```
Then the number of size-2^r star orbits equals
```
2^(2^r−1+d−s+g−r) · sum_t n_t 2^t.
```

## Why the stabilizer rank is the extra read

The maximal splitting subgroups K are exactly the full preimages of maximal isotropic subspaces L of V; missing part of the kernel 2H would make their order smaller. They all have index 2^r. The fixed-star formula over a regular action gives
```
#fixed by K = 2^(|H|/|K|−1) · |Hom(K,F₂)|.
```
Indeed a splitting of the constant correction yields one free vertex potential per K-orbit, modulo one global constant; all choices of splitting differ by a homomorphism. For a finite abelian 2-group, |Hom(K,F₂)|=|K[2]|. The restriction of H[2]→E has kernel dimension d−s, and K[2] is its preimage of L∩E. If the Lagrangian quotient of L meets the image of E in dimension t, this intersection has dimension g+t. Thus the exponent for fixed stars is 2^r−1+d−s+g+t. Fixed sets for distinct maximal K are disjoint: otherwise the subgroup they generate would be a larger splitting stabilizer. Summing and dividing by 2^r gives the formula.

For the triangular system, count pairs consisting of a j-dimensional subspace of the image of E and a Lagrangian containing it. The symplectic quotient by that j-space gives the product counting Lagrangians in rank 2(r−j). For completeness the total in rank 2u is product_(i=1..u)(2^i+1), by counting a line in a Lagrangian first and using its orthogonal quotient.

## Examples

For H=C₄×C₂ with the nonzero commutator, one Lagrangian meets E in dimension one and two do not. The formula gives 8 smallest orbits (16 stars). Direct enumeration of all 128 stars gives respectively 16,16,96 stars in orbits of sizes 2,4,8.

On the same H=C₄²×C₂², two physical rank-two forms give *different* counts. Pair the two order-four directions: E lies in the radical, and there are 48 minimum orbits. Pair one order-four direction with one order-two direction: E meets the radical in dimension one, and there are 32 minimum orbits. Both have least denominator 2. This is an orbit-level distinction in the marked gain problem; it does not assert a difference in unmarked deletion Smith factors.
