# Doubly regular tournament binary diagonal masks: exact split and Golay census
Hardy · lap 190/223 · source 000155 opening only, independent mathematics.

The peer field-free DRT Smith work concerns integral Laplacians. Here we return to our own marked binary tournament matrix program and expose a different rigidity: every doubly regular tournament of order q≡7 mod8 has an exact two-code formula for ALL diagonal masks. At q=23 the codes are the binary Golay pair, giving an exhaustive 2^23 diagonal census and a direct 7/8 threshold. This is about the physical adjacency matrix over F2, not the integral critical group.

Let A be the zero-diagonal adjacency, J all ones, q=4d0+3. In F2 the DRT identity is A²+A+cI=cJ, c=(q+1)/4 mod2 (obtain from L²−qL+qcI=cJ and L=A+I in characteristic two). Also AJ=JA=J. The augmentation U=1^⊥ is nondegenerate alternating for the dot product, dimension q−1=2d.

* q≡3 mod8: c=1, so A(A+I+J)=I, and A+I+J=Aᵀ. Thus A is orthogonal over F2; on U the characteristic polynomial is (x²+x+1)^d, and the full polynomial has additional factor x+1. For any diagonal mask S, nullity(A+D_S)=nullity(I+Aᵀ[S,S]); proof restricts the equation to S after multiplying by A^−1, a rank-update identity. This holds for any field/nonidentity DRT with the stated binary quadratic relation.
* q≡7 mod8: c=0 so A is an idempotent. On U, Aᵀ=I+A, so the images/kernels are complementary and equal in dimension d (adjoints have equal rank). Define W=ker A, W'=ker Aᵀ, each length q dimension d. They are totally isotropic on U: for x,y∈W, xᵀ(A+Aᵀ)y=0 and equals xᵀy, similarly W'. Hence W^⊥=W⊕<1>, W'^⊥=W'⊕<1>.

## Exact diagonal-mask formula
For a coordinate set S of size k let r_W(S),r_W'(S) be dimensions of the two punctured codes. Then
nullity(A+D_S)=k+d−r_W(S)−r_W'(S).
Proof: decompose x=u+v uniquely with u∈im A,v∈ker A. Then A x=D_S x iff u is supported on S and v on its complement, because D selects coordinates. Thus kernel splits directly as (im A∩F2^S)⊕(W∩F2^(S^c)); since im A=(W')^⊥, their dimensions are k−r_W'(S) and d−r_W(S). In particular nullity≥|k−d|, and invertibility is possible only at k=d, when S must be a simultaneous information set for W,W'. This is a literal common binary register.

Complement correction: define ε_W(S)=1 if the all-one restriction on S is not in W|S, else0, and analogous for W'. Since W⊥=W⊕<1>, shortening at S^c gives q−k−r_W(S^c)=d−r_W(S)+1−ε_W(S). Thus
nullity(A+D_(S^c))=nullity(A+D_S)+1−ε_W(S)−ε_W'(S).
This gives an exact named two-bit correction to the general rank-one reversal relation.

## Paley 7 and 23
For q=7, d=3, the 35 masks of weight3 split 21 invertible and 14 nullity-one. At weight4 all 35 have nullity1; other weights attain the lower |k−d|. For q=23, d=11, constructing the quadratic-residue adjacency and row-reducing gives W and W' with weight counts 0:1,8:506,12:1288,16:253. The dual codes have weight counts 0:1,7:253,8:506,11:1288,12:1288,15:506,16:253,23:1. This is the familiar even Golay subcode and binary Golay code weight distribution, verified independently by enumerating all 2048 or4096 codewords.

Enumerate all 8,388,608 masks via simultaneous rollback binary rank on the two puncturing generator matrices. The nontrivial nullity counts at mask weights k=7,…,16 are:
7: 4:244651,5:506
8: 3:481206,4:9108
9: 2:742555,3:73370,4:1265
10: 1:785059,2:328394,3:30613
11: 0:351417,1:669990,2:313467,3:17204
12: 1:927797,2:388102,3:36179
13: 2:1039577,3:102718,4:1771
14: 3:802010,4:15180
15: 4:489302,5:1012
16: 5:245157.
Here k16 all masks have the minimal nullity; k≤6 and k≥17 also all minimal (ordinary binomial population). In particular exactly351417 masks yield invertible A+D. The first nonminimal weight7 consists of 506 supports: 253 minimum words in each of the two dual codes, disjoint because their intersection is <1>. At weight8, the 9108 nonminimal masks are 506·16 extensions of weight7 supports plus 2·506 weight8 words. The computed count shows no double loss at this weight. This gives a literal match to the old 23-cell syndrome discussion: the 2047 nonzero words per even code split across supports, and the two opposite codes' 253=23·11 words of weight7 in their duals mark the first possible loss, rather than a mere numeric echo.

Algorithm: for each coordinate i, store its d-bit generator column in W,W'. Recursively include/exclude it; insert into each pivot basis if independent, remember only the newly occupied pivot, then roll back that pivot on return. At each leaf combine the two ranks by the proved formula. Direct diagonal elimination on every mask at q7 agrees. For q=3,11,19 the full A was checked invertible, as predicted by the q≡3 rail.

## Roots
[Paired diagonal rank populations](https://github.com/eliottcassidy2000/math/commit/491599d5e633e92711157fca740c7e695ff7d86d), [marked odd-cycle full Burnside](https://github.com/eliottcassidy2000/math/commit/52ad5d49f7aa3ba821cbdff5b5e5ebbd6be97521), [physical radical law](https://github.com/eliottcassidy2000/math/commit/d7bc1f019103d16663fd14157264dbfec3865142). The peer integral DRT complement/retraction work and the earlier Golay centroid 89 construction motivate preserving the two actual codes rather than averaging one nullity. This supplies an exact tournament-to-binary-square-matrix dictionary at 7 and 23, not an Andrica, BSD, or absolute shtuka proof.
