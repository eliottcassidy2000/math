# Matrix-register automorphism towers: the 3-to-4 transition and terminal ninth rung

This extends the [seventh-rung module calculation](shannon-ternary-wreath-seventh-rung-module-cohomology.md) and independently matches [Hardy's eighth rung](hardy-ternary-wreath-eighth-first-centerless-rung.md) and [Gauss's ninth](gauss-ternary-wreath-first-complete-ninth-rung.md). There is a useful new distinction between the square matrix registers of dimension 3 and 4, and their rectangular mixed forms.

Let B(d,k)=Mat_(d x k)(F2) additive semidirect GL_d(2), acting by left multiplication, with d,k in {3,4}. Counting B as rung zero, their exact ordinary tower heights to a complete group are:
```
d k   |B|         |Aut B|          terminal order    first complete rung
3 3   86016       115605504        115605504            1
3 4   688128      221962567680     221962567680         1
4 3   82575360    13872660480      13872660480          1
4 4   1321205760  26635508121600   53271016243200      2
```

The 3x3 square acquires a nonsplit fourth dimension on the *output* side, blocking a swap of its two isomorphic simple factors. The 4x4 square does not; its two sides can still swap at one more rung. A rectangular register needs no swap. Thus matrix size alone does not determine how much symmetry is retained: an asymmetric cocycle extension can force a symmetric underlying square to stabilize sooner.

## Proof

Write L_d=GL_d(2), V_d natural. The additive matrix bank is O2(B) since L_d is nonabelian simple. Aut(L_d) consists of inner automorphisms and inverse transpose. The latter cannot lift, since V_d and V_d* are inequivalent, even after repeated direct sums. Indeed an irreducible reciprocal polynomial of degree d with different trace coefficients (x³+x+1 for d=3 and x⁴+x+1 for d=4) gives unequal traces; more directly the elementary transvections allow no nonzero invariant bilinear form on V_d. The centralizer on V_d^k is GL_k(2). The complement shifts are precisely cocycles, with group composition induced by linear changes and quotient conjugation. Hence
```
Aut B(d,k) = (M_d tensor V_k) semidirect (L_d x L_k),
M_d = Z^1(L_d,V_d) with the natural conjugation action.
```
Here V_k may be chosen as the natural module by identifying the multiplicity action; direct/dual conventions merely conjugate the corresponding GL_k by inverse transpose.

For d=4 the earlier Cayley-graph computation gives dim Z1=4, hence M4=V4. For d=3 the 168-element replay below gives dim Z1=4 (8 principal cocycles and 8 nonprincipal). Under conjugation, the principal cocycles form natural V3 and the quotient is trivial. In fact M3 has no nonzero invariant vector: invariance of a cocycle delta under each g implies the coboundary of delta(g) vanishes, so delta(g)=0 by V3^L3=0. Thus this extension is nonsplit. Its derived submodule is V3 (the quotient is trivial, and V3 is simple and nontrivial). End_L3(M3)=F2: any module endomorphism acts scalarly on the submodule and quotient. Unequal scalars would split the extension; equal scalars differ from that scalar map by an invariant map from the trivial quotient to V3, necessarily zero. The connecting map H^0(L3,F2)->H^1(L3,V3) is an isomorphism, both dimensions one, and H^1(L3,F2)=0 by perfection. Therefore H^1(L3,M3)=0.

In Aut B(d,k) the normal binary module is characteristic and the two simple quotients cannot be interchanged when d != k. When d=k=3, swapping is impossible because the output-side module M3 has a one-dimensional coinvariant quotient and the input-side V3 has none; the outer inverse-transpose on either side is also impossible, using the simple derived V3 or the natural module V_k. End of the tensor module consists only of scalars, by the two commuting factor actions. H^1 of the product is zero: restrict to the output group, where H^1(M_d)=0, subtract a principal cocycle, and the other group must take values in the output-fixed space, which is zero. Hence all these first groups are complete unless d=k=4.

For d=k=4, the tensor flip genuinely lifts and gives the second group (V4 tensor V4) semidirect ((L4 x L4) semidirect C2). This group is complete. In its quotient, the base L4 x L4 is the characteristic socle; any automorphism of the quotient acts on base by factorwise automorphisms and possible swap. This action determines it faithfully, since the base has trivial centralizer. The quotient actions with duality on either side cannot lift on the module, and all other quotient actions are inner. The module still has scalar endomorphisms. Cocycles vanish cohomologically by restriction to the base, where H^1 is zero, then using the zero fixed space of the base. The action on the module is faithful and fixed-space zero, so the full group is centerless.

For the ninth rung of the original tournament, its eighth group is Q x H x B(3,3), with Q,H complete from the preceding computation and the eighth-rung proof. The factors are directly indecomposable and pairwise nonisomorphic: Q has characteristic 3-core, the binary-core factor H has quotient A8 x L3 with the shared irreducible tensor connecting its two simple factors, and B(3,3) has simple quotient and faithful natural action. After taking Aut B(3,3), that factor remains directly indecomposable: the binary normal module has scalar endomorphisms and faithful quotient action, so a product decomposition would split the module or have a nontrivial factor centralizing it. Krull--Remak--Schmidt on centerless direct products leaves just permutations of isomorphic factors (none). Thus the ninth group is complete. Multiplying the eighth order by 115605504/86016=1344 gives **22,702,409,372,666,225,932,369,920**. The first centerless rung is 8, and the first complete rung is 9, from the original order81 tournament symmetry group. This is a finite theorem about that ordinary tower, not a general undecidability or Collatz reduction.

## 168-element cocycle replay

Row-major 3x3 bit matrices, identity 273, generators 140 and275. BFS reaches all 168 elements. For every 64 possible cocycle value pairs (a,b) propagate delta(gs)=delta(g)+g delta(s), reject conflicts. Exactly 16 survive: a in {0,3,5,6}, b in {0,1,4,5}. Coboundaries inject V3 (there are no fixed natural vectors), giving the claimed nonzero one-dimensional H^1. In the d=4 case use generators 16920,33827 and the 20,160-element replay in the seventh-rung proof. All numbers in the table follow from 2^(dim M_d*k)*|L_d|*|L_k| and the one additional flip for (4,4).
