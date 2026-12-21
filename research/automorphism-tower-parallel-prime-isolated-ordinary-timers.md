# Arbitrarily many independent ordinary-Aut timers, with exact completion time

The [e=2 family](shannon-perfect-rotation-e2-ordinary-countdown-affine-binary-carry.md) now has an exact [first-complete clock](automorphism-tower-e2-exact-first-complete-rung-and-tall-lower-bound.md). A single timer is not a program. Here we construct a parallel bank of arbitrarily many genuinely independent timers, prove that the ordinary Aut does not mix them, and compute its exact stopping times without any marked external selector.

## Prime-isolated families
Choose distinct odd primes p_i≥5 with p_i not dividing p_j−1 for i≠j. Arbitrarily large such finite sets are available among primes in a dyadic interval (P,2P): if p_j−1 were a positive multiple of p_i smaller than 2p_i, it would equal the odd number p_i, impossible. Choose e=2 minimal-field perfect-core seeds G_i=G_(T_i,2)(p_i), T_i≥2. Require the nonabelian simple types of distinct timer families to be disjoint: the large PSL_(p_i²)(F_qi) and the smaller PSL₂(F_pi). This is satisfied by distinct parameters in the stated range (the classical small-rank coincidences do not occur); equivalently one may impose disjointness as an explicit check on the input simple groups.

At every local timer rung:
* the cyclic composition factors have primes dividing p_i(p_i−1), since the minimal field order divides p_i(p_i−1), the graph part is binary, and the later phase groups are 2-groups;
* the nonabelian simple types are the two specified above;
* the centralizer of its perfect residual is initially a cyclic p_i-group, then the live companion L_r=F_(p_i)²⋊U(p_i^r), or trivial once all final full affine blocks are deposited. The L_1 scalar block is included in that live designation. This follows from the exact local formulas and faithfulness of the old affine banks.

## Independence lemma
Suppose a finite product of groups A_i has these properties at some rung. In an arbitrary automorphism of their product, project onto A_i and let H_j be the image of the j-th source factor there. These are commuting normal subgroups generating A_i. The perfect residual of A_i is the product of their perfect residuals, since derived series of a product of mutually commuting subgroups are products of the separate derived series. For j≠i the perfect residual of H_j is trivial: a nontrivial perfect image would have a nonabelian simple composition factor common to source and target, impossible by disjointness. Therefore the perfect residual of A_i is contained entirely in H_i. All H_j for j≠i centralize it.

Each such H_j is now a solvable image of A_j and has order prime to p_i (cyclic composition factors of A_j have primes dividing p_j(p_j−1)). If the centralizer of the perfect residual of A_i is a p_i-group or trivial, H_j=1 immediately. Otherwise this centralizer is L_r. A p_i'-subgroup of L_r injects into the cyclic unit quotient and is abelian. Project all images to the live direct factor L_r. They generate L_r, so its derived subgroup F_(p_i)² is in the image of H_i alone because all other images are abelian and commute. Every cross image centralizes that translation group. But its centralizer in L_r is precisely the translations times the principal-unit subgroup, a p_i-group. Again H_j=1.

Thus all cross projections vanish, and
```
Aut(∏ A_i) = ∏ Aut(A_i)
```
as the actual induced product, not just up to an isomorphism after forgetting marks. This argument uses characteristic perfect residuals and the mixed translation-scalar read, rather than an unjustified general assertion that Aut preserves products.

## Exact parallel timer
Inductively the independence lemma applies at every ordinary rung of G=∏G_i, including after one local clock has completed. Thus
```
Aut^n G = ∏ Aut^n G_i.
```
In particular for n≥3 the center's p_i-primary live height is max(0,T_i+2−n). Each prime independently marks the termination of its local live interval at n=T_i+2, even while other primes still retain center. The first centerless rung of the group is max_i(T_i+2). The first complete rung is
```
max_i (T_i+3+R(T_i)),
R(T)=max({a−(T mod 2^(a+1))+1: 2^(a+1)≤T, T mod 2^(a+1)≤a} ∪ {0}).
```
The lower bound is exact because an outer automorphism or nonzero center of any one local group extends by identity, and at simultaneous completion no cross action is possible by the same independence lemma.

This gives independent predetermined timers in infinitely many prime-isolated charts; their complete-rung time implements an AND-like simultaneous quiescence (maximum). The local affine deposits still follow their own intrinsic binary carry, so collapsing the whole bank to a center order loses actual stopping information.

## Connection to the earlier structures
* The prime hexagon/Ferrers exponent box separates local slots with disjoint prime support; here the separation is realized by actual characteristic factor dynamics.
* Recamán's visited set is local to the prime-marked affine deposits, not recoverable just from the currently nonzero central register.
* The earlier arithmetic tetrahedron's mixed shear is decisive: even a cross image with tame order must commute with the live translation leg and so vanishes. Keeping the fourth relation is what makes the bank genuinely independent, rather than a product-order calculation.
* A tournament of perspectives can label prime clocks, but no externally selected arc is used by this ordinary-Aut construction.

No machine-controlled increment, conditional branch, or universal halting simulation follows. The new benchmark is an arbitrary collection of actual ordinary countdowns with an exact global completion law; a subsequent coupler must violate the prime-isolation condition in a controlled way without merging the named residuals.
