# Integral Smith reduction of regular tournament doubling

Ordered session 155/223; pinned crypto-notes manifest directory 000114 (manifest only). Independent integer linear algebra following 113's centered Gram doubling, and earlier repository Smith/Tate marked lattice themes.

Let S be signed skew adjacency of any regular tournament of order n, so S1=0=1^TS. Its doubled signed skew matrix, in plus/o/minus coordinates, is
S'=[[S,-1,S+I],[1^T,0,-1^T],[S-I,1,-S]].
Set K=2S²-I=-(I+2G), G=SS^T. **Theorem:** over the integers S' is unimodularly equivalent to diag(I_n,K,0). Therefore
coker(S') ≅ Z ⊕ coker(I+2G).
In particular its entire integral torsion, not just its determinant or rational spectrum, is the Smith group of the old positive definite shifted Gram matrix.

## Explicit elimination
For input (x,z,y), x,y length n and z scalar, define
u=x+y, v=y+Su-z1, w=u-2z1.
These are integer unimodular coordinates (v,w,z): invert u=w+2z1, y=v-Su+z1, x=u-y.
The output blocks (R_+,R_o,R_-) become
R_+=v,
R_o=1^T w-2*1^T v,
R_-=K w+(I-2S)v.
Subtract (I-2S)R_+ from R_- to obtain K w. Add 2*1^TR_+ and then 1^T times the new bottom block to R_o; it vanishes because 1^TK=-1^T. Every row operation is unimodular. This establishes the claimed block Smith reduction with no division by 2, n, or any prime.

## Corollaries
- Over EVERY field F, nullity(S')=1+nullity(I+2G). In characteristic2 this is exactly1. Over R, I+2G is positive definite, so S' always has rank2n, even when the old S had extra kernel.
- Torsion order of S' equals det(I+2G). Its nonzero maximal Pfaffian minors have squared magnitude det(I+2G) (primitive kernel generator is all ones). The determinant is a square, by the usual skew eigenvalue pairing or the identity det(I+2G)=det(I+sqrt(2)S)^2.
- For every prime p, all nontrivial p-adic Smith factors of the doubled skew form are exactly those of I+2G, not merely an upper bound.

For a DRT, G=nI-J, so I+2G=(2n+1)I-2J. Its Smith group is (Z/(2n+1))^(n-1): on sumzero integer vectors the operator is scalar, and det=(2n+1)^(n-1); more directly over Z/(2n+1) the image of J has rank1 because gcd(2,2n+1)=1 and the rank-one correction generates exactly that line. Thus doubling gives the familiar DRT torsion at the new odd order 2n+1 without losing the integral register.

Three roots: exact Smith/Tate torsion from early ordered sessions, skew Gram signed tournament algebra, and the absolute-shtuka distinction between rational rank and integral local lifting. This is a complete integral equivalence for a named construction, not a general absolute-shtuka construction.
