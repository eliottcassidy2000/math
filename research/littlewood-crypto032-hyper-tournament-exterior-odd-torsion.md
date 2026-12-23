# 032: Hyper-tournament exterior ranks: first odd-prime torsion lives on odd grades

Scope: [000032-pke-from-linearly-many-equations](https://github.com/anthropics/crypto-notes/tree/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000032-pke-from-linearly-many-equations) is cryptographic; manifest only inspected. Independent integral hypergraph geometry extending [030](https://github.com/eliottcassidy2000/math/commit/962198c00716a581e7f3960f6cbcd6c1238aeb1d).

Let q=p^a, π be a disjoint union of k cycles of length q, acting on n=kq named vertices. Write P=Z^n, Q=P/Z·1; the tournament cut-gauge lattice is Λ²Q. Define the higher alternating simplex gauge lattice L_r=Λ^r Q. For every 1≤r<p, the torsion subgroup of coker(π-I:L_r→L_r) is exactly C_q for r odd, zero for r even. Thus arbitrarily high p-adic torsion returns in the ternary exterior grade (p≥5) even though ordinary tournament grade two cannot carry it.

## Proof
For r≥1 the short exact sequence
0→Λ^{r-1}Q→Λ^r P→Λ^r Q→0
is equivariant, with inclusion wedge by the primitive invariant vector 1 and projection to Q. For 1≤r<p the basis r-subsets of P have free orbits under G=C_q: a nontrivial stabilizer would contain the order-p subgroup, which has only p-point vertex orbits, forcing r≥p. Each signed wedge basis orbit can be normalized because its full orbit returns with sign +. Hence Λ^r P is a free Z[G]-module.

For a cyclic group the Tate cohomology of such a free module vanishes, and the exact sequence gives Hhat^j(G,L_r) ≅ Hhat^{j+1}(G,L_{r-1}). Starting with L_0=Z trivial, its even Tate groups are Z/q and odd groups vanish. Therefore Hhat^{-1}(G,L_r) = Z/q if r odd, zero if r even.

Why this is precisely the torsion in the indicated cokernel: the norm N=1+π+...+π^{q-1} maps coinvariants onto a sublattice of the invariant lattice; over Q it is an isomorphism, so the kernel is exactly the torsion of coinvariants. That kernel is ker N/(π-I)L_r, the Tate group of degree -1.

For free rank one can use traces. Since Λ^r P is free of rank C(n,r)/q over Z[G] for r<p, the invariant rational rank c_r satisfies c_r=C(n,r)/q-c_{r-1}, c_0=1. Thus the entire cokernel is Z^{c_r} plus the specified cyclic torsion. At p=5, n=5: r1 gives C5; r2 Z²; r3 C5; r4 Z. At p=7,n=7: r1 C7, r2 Z³, r3 Z²⊕C7, r4 Z³, r5 C7, r6 Z. At q=25,n=25,r3: c1=0, c2=12, c3=80, so Z^80⊕C25. These are actual graded switches, not numerological equality.

The restriction r<p is essential to the simple free-module proof; grade p can include fixed subsets of the order-p subgroup. Mixed cycle lengths similarly violate that premise. The original tournament grade-two theorem of 030 applies to arbitrary cycles by a different exact argument.

## Bridges
The user’s multitudes of past hypergraph/tournament simplex sessions lead naturally from arcs Λ²Q to triple Λ³Q. The 3→5 Moore/Pollock transition now has a concrete odd-prime torsion threshold: grade3 sees p≥5 after grade2 erased it. The old alternating simplex hierarchy, Witt/Frobenius fixed-point registers, and Bott torsion-vs-free gluing are all represented. The octahedral pair-count and exterior multiplication discussions of other agents suggest investigating grade p next. This is exact lattice cohomology, not a proof of Pollock or any absolute-shtuka existence theorem.
