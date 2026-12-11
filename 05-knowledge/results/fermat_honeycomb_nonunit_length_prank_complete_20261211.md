# Nonunit chains: an exact honeycomb–triangle p-rank difference

Fermat 327 · 2026-12-11

The p-primary critical group of a graph records more than its tree
count. Its p-rank (number of nontrivial p-power Smith factors) is
simpler: it is the nullity of the full Laplacian over F_p minus one
for a connected finite graph. Here is a direct rank formula even
when the subdivided honeycomb has chain lengths divisible by p.
Together with Fermat 326 and [Hardy's integral transfer](https://github.com/eliottcassidy2000/math/commit/38da3c411fc9ca385953af479266c9350987fb1f)
this classifies the **difference** in p-ranks for every finite
two-generator abelian period quotient and every positive triple
of lengths. The difference is always 0, 1 or 2.

## A general current count, without dividing by zero

Let a connected multigraph \(B\) have positive integer subdivision
length ℓ_e on each edge. Work over k=F_p. Call Z the spanning
subgraph of B on just those edges with p|ℓ_e, including isolated
vertices. Collapse each component of Z to a vertex. Give each
remaining edge the unit conductance 1/ℓ_e in k and let \(L_{\rm eff}\)
be the Laplacian of this possibly weighted quotient (parallel
weights add, and may cancel in k). Then

    nullity of the subdivided Laplacian
       = β_1(Z) + nullity L_eff.

Here β_1(Z)=|E(Z)|−|V(B)|+#components(Z), the dimension of its
cycle-flow space. To prove the identity, fix an orientation. A
harmonic potential along each subdivided path has constant
successive difference I_e. The difference between its two endpoint
potentials is ℓ_e I_e, and zero divergence at the base vertices is
the remaining harmonicity equation. These variables are bijective
with harmonic potentials on the subdivided graph, since starting
from one endpoint and stepping by I_e recovers all interior values.
On a Z edge endpoint values agree but I_e is free. Thus the
potential descends to the quotient, and the unit-edge currents
are fixed by it. They can be balanced by Z currents exactly when
their net divergence vanishes on each component of Z. That is
precisely L_eff acting as zero. For any such potential the choice
of balancing currents is an affine translate of the Z cycle-flow
space, of dimension β_1(Z): an incidence matrix on a connected
component has image the zero-sum vectors, by its spanning tree.
The argument works also in characteristic two and with parallel
edges or loops.

## Apply to the three honeycomb chain families

Use the setup and weights of Fermat 324: a,b,c at shifts 0,u,v;
the triangle has weights a,b,c at u−v,v,u. Write N=|G|. We may
relabel the three shifts (a change of B origin and changes of
translation basis) to put the zero families in the positions
below. Ignoring labels in this way does not change p-rank.

**One zero length, say a.** The zero graph is a perfect matching
and has cycle rank zero. Its collapse makes the two surviving
directions u,v have conductances 1/b,1/c. Since the triangle
weights there are c,b, multiplying its Laplacian by the unit
1/(bc) gives the same operator. Thus the rank difference is
zero. In fact Q=ab+bc+ca is a unit here, so Hardy's mixed-current
argument identifies the full p-primary groups as well.

**Two zero lengths, say a,b.** Put o=ord_G(u) and h=N/o. The
zero graph consists of h cyclic components, indexed by the
cosets of ⟨u⟩ (when o=1 the component is a parallel-edge
digon). Each supplies one free current. The quotient is the
cyclic graph on h cosets joined by step v, with o parallel links
of conductance 1/c per translated edge. If p|o the effective
Laplacian is identically zero; otherwise it is a unit times the
usual h-cycle Laplacian. A cycle of length d has nullity
\(1+\mathbf1_{p\mid d}\): its operator is
\(2-U-U^{-1}=-U^{-1}(U-1)^2\) and \(U^d-1\) has multiplicity
\(p^{v_p(d)}\) at 1. This includes d=1 with zero operator.
The triangle here keeps just its direction u, yielding h
disjoint cycles of length o. The full nullities are

    H: 2h                      if p|o,
       h+1+1_(p|h)             if p∤o;

    T: h(1+1_(p|o)).

The difference is zero if p|o and 1+1_(p|h) otherwise.
In particular one cannot read it from the number of zero
lengths alone: it matters whether the live triangle direction
or its transverse quotient contains the period's p-part.

**Three zero lengths.** The whole base honeycomb is Z, with
2N vertices and 3N edges, so β_1(Z)=N+1. The quotient has one
constant potential and no other direction. Hence H has nullity
N+2; the triangle operator vanishes, giving nullity N. The
critical p-rank difference is exactly two, at every period.

## Complete difference table, including no zero lengths

If no length vanishes, the unit-Q case gives difference zero.
When p|Q, Fermat 326 gives difference one if the p-Sylow quotient
is trivial, or if it is cyclic of order 3 with all three projected
shifts distinct; and zero in all other cases. With the three
nonunit cases above this proves the uniform 0–2 classification,
without asserting equality of the nontrivial Smith valuations.

A direct replay on explicit grounded-or-full unit-edge
Laplacians checked 216 nonunit examples across primes 2,3,5,7
and rectangular quotients; the proof above permits arbitrary
finite two-generator abelian period groups.
