# Exact basins for products of different two-copy swap terminals

Let S_1,...,S_k be pairwise nonisomorphic nonabelian complete simple groups. Assume that each has trivial Schur multiplier and is not a projective special linear group over a finite field. Put
$
 D=\prod_{i=1}^k S_i^2,\qquad V=(C_2)^k,\qquad T=D\rtimes V,
$
where coordinate i swaps the two copies of S_i. Assume k>=1. This simultaneously has the repeated-factor swaps of the [one-packet terminal](./gauss-swap-wreath-terminal-splitting-and-binary-companion.md) and the fixed names of the [distinct-simple product terminal](https://github.com/eliottcassidy2000/abstract-structures/blob/ab722f1b97c77fb8321740e790ff1eb1922aa9c0/abstract-concepts/automorphism-tower-product-of-nonlinear-simple-terminal-basins.md).

**Theorem.** The entire finite-group basin of T under ordinary Aut consists of exactly
$
 \{D\rtimes W: W\le V\}\ \cup\ \{D\times C_2\}.
$
Every proper seed reaches T in one step and has no predecessor at all. The count is $1+\sum_{r=0}^k {k\brack r}_2$, giving 3, 6, 17, and 68 at k=1,2,3,4. The basin is indexed by actual subspaces, not just dimensions. For instance in two packets a swapped first pair, a swapped second pair, and a simultaneous swap give three distinct one-dimensional seeds.

## Lifting and the full output

Suppose H=Aut(G) contains a normal copy of D with H/D abelian. Then D is contained in I=Inn(G). Indeed I∩D is a product of individual simple factors. Any missing factor centralizes I: for a member of I and an element y of the missing factor, their commutator lies in I∩D. Looking at the missing coordinate first rules out permuting it and then forces the member of I to fix y. The missing simple factor would therefore be a composition factor of C_H(I), as it is a direct factor of C_H(I)∩D. This is ruled out by the [central-automorphism ring lemma](./hardy-mathieu-terminal-no-nilpotent-entry.md): all nonabelian simple composition factors of C_H(I) are PSL groups. This proof is the same factor-by-factor lift as in the one-swap case, and does not require the two-copy packets to have equal cardinalities.

Since H/D is abelian, $I'=D$. The inverse image of D in G is a characteristic central extension by Z(G). Its multiplier is trivial: the simple factors have trivial multiplier and perfect abelianizations, so the cross terms vanish. The inverse image splits as a direct product with Z(G); its derived group is a characteristic lift of D. Write $B=G/D$. The conjugation and quotient maps identify G with the fiber product of Aut(D) and B over Out(D)=V: injectivity uses centerlessness of D, and each fiber is filled by multiplying a lift by D. Since Aut(D)=D⋊V splits, $G=D\rtimes_\rho B$ for a map $\rho:B\to V$. No named decomposition of B is required.

All automorphisms are compatible pairs of automorphisms on D and B, acting coordinatewise on that fiber product. The compatibility test reduces to $\rho\beta=\rho$ because V is abelian. Thus
$
 \operatorname{Aut}(G)\cong T\times\operatorname{Aut}(B,\rho).
$
In particular T is complete by taking B=V and rho the identity. It is radical-free: a solvable normal subgroup intersects D trivially and so centralizes D, whose centralizer in T is trivial. Its abelianization is V, of even order.

## Stop test, binary subspaces, and absence of additional predecessors

If Aut(G)=T, the marked fixer of B must be trivial. Inners are in that fixer, so B is abelian. Inversion is also in it because the target is binary, so B is elementary binary. If rho is injective, its pointwise fixer really is trivial. If rho is not injective and has nonzero image, a nonzero shear from a complement of the kernel into that kernel fixes rho. If rho is zero, its fixer is the full general linear group, trivial only at ranks zero and one. Thus the accepted B are the injected subspaces W (including rank zero) and the extra trivial-map rank-one case. Two injections with the same image give isomorphic seeds; different images cannot do so since D is the derived group and the induced conjugation on Out(D) is trivial. The extra seed has nontrivial center, unlike the injected seeds.

No proper seed has a predecessor: if H is such a seed and is itself an Aut group, then H/D is abelian and the full-output lemma forces a direct factor of type T in H. The proper seeds have smaller order than T except D×C2 at k=1, when its nontrivial center still rules out equality. Alternatively the [binary companion trap](./gauss-swap-wreath-terminal-splitting-and-binary-companion.md) says a nontrivial direct companion of T can never disappear. The finite list here is thus an accepting-basin obstruction rather than a general obstruction to halting in unrestricted finite-group towers.

The subspace is the retained mark: at k=3, the seven lines and seven planes of the binary three-space give fourteen different proper subspace arrivals. Reading only rank would collapse each of those seven-element families. This is exactly the sort of distinction between an address and its scalar size that the [packed tournament matching test](./nemenyi-recaman-packed-layers-one-erasure.md) needs, although here the next Aut deliberately erases the subspace in one step.
