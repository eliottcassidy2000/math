# Paley pants twists survive the ambient simple group; the four-prime clock splits differently

Start with the [89/23 Golay overlap](https://github.com/eliottcassidy2000/math/commit/3646ec9c60166907c62eb2d7992e3de9d43495cd). Its **two separate uses** below are exact: torsion at a marked cut and arithmetic evolution on the overlap matrix. Neither substitutes for a cofinal gluing argument on [Erdős #592](https://www.erdosproblems.com/592).

## What the intrinsic 55|34 split sees in the other partition

[Euler's intrinsic cut](https://github.com/eliottcassidy2000/math/commit/0b54b0b4daf2771bf672c0ae473e8ea2b4fb80f1) separates the 55 transitive triples at each centroid from the 34 remaining errors. In the order-89 sector partition this gives two overlap matrices, respectively **2A+3Aᵀ** and **I+A+2Aᵀ**. Indeed in the eight-orbit table in the [clock note](https://github.com/eliottcassidy2000/math/commit/3646ec9c60166907c62eb2d7992e3de9d43495cd) the two cyclic triples are {1,2,20} and {1,7,15}, with offsets 6 (square) and 22 (nonsquare). Removing them, the singleton, and the nonsquare pair leaves two square and three nonsquare orbits. This refines the size coincidence but still does not identify the intrinsic 55 and 34 pieces with Fibonacci subintervals.

## A marked order-11 seam has eleven genuinely different gluings

Let G=23:11, the square-affine group of Paley(23). Write an element as (x,r) acting by s↦2^r s+x on F₂₃, with r mod 11. The [centroid stabilizer calculations](https://github.com/eliottcassidy2000/math/commit/b0785196b5c551d79d8d10c9ca8da190304a0b87) identify G in the full binary Golay symmetry group M₂₃. The [ATLAS coset representation](https://brauer.maths.qmul.ac.uk/Atlas/v3/permrep/M23G1-p40320B0) has precisely 40,320 charts of this type. The simple group acts on the family of charts, not as a symmetry group preserving the arrows of one chart. Indeed any finite tournament's automorphism group has odd order: an involution would reverse its transposed pair.

A marked flat G-chart on a pair of pants is an ordered boundary triple (g,a,b) with gab=1. Given two such triples with inverse seam labels, the relative gluing choices are acted on by the centralizer of g. The precise quotient is the double coset of this centralizer by the two stabilizers of the full triples. In particular when both triples generate G, their stabilizers in G are trivial and there are |C_G(g)| distinct twists. A nonidentity multiplier (order 11) has centralizer C₁₁ after translating its fixed point to zero; a nonzero translation (order 23) has centralizer C₂₃. Thus those seams have respectively 11 and 23 twists. This is more than reading the three boundary orders.

For a concrete seam take g=(0,1), a=(1,1), b=(ga)^−1, and the other pants (g^−1,d,e) with d=(11,−1), e=(g^−1 d)^−1. Both triples generate G (the differing affine fixed points yield a nonzero translation), and all six boundary labels have order 11. Twist the second pants by g^k. The marked loop given by multiplying a with the twisted d is the translation by
```
1−2^k modulo 23.
```
For one twist its order is 1; for the other ten it is 23, split five each between the two Paley direction classes. Those eleven configurations also remain distinct up to simultaneous M₂₃ conjugacy: their boundary holonomies generate exactly G, so any such conjugator must normalize G. Its characteristic translation subgroup is C₂₃; the normalizer of that cycle in the coordinate symmetric group is the full affine group. A nonsquare multiplier swaps the two cyclic Golay root orbits and does not preserve the code, so the intersection of that normalizer with M₂₃ is G itself. Thus passing to the simple ambient group does not kill the twist.

This complements [the A₄/A₅ torsion obstruction](https://github.com/eliottcassidy2000/math/commit/6016490bcf97f26fdf83e9bd49e1186830aaa106) and [the PSL₂(23) chart comparison](https://github.com/eliottcassidy2000/math/commit/569062322ad5207ceed6911ee9a9c004c216ef8b). Identical local boundary orders can conceal a mixed loop. To use this on an ordinal coloring, one would still have to produce actual compatible marked wings and control their relative twists cofinally.

## The prime quartet reads the same overlap four ways

Put M=I+3A+5Aᵀ for the centroid-versus-multiplicative overlap. On the constant line its multiplier is 89. On the sum-zero space its polynomial is Z²+6Z+32, with discriminant −92. The prime quartet {101,103,107,109} therefore has the following exact clock orders (the arithmetic carrier viewpoint is inherited from the [tournament carrier archive](https://github.com/eliottcassidy2000/math/blob/1d5ef359aa7d61aea2c96c27a310583f89cd5f63/05-knowledge/results/number_theory_tournament_carriers_s651.out)):

| p | Constant order of 89 | Other component | Sum-zero order |
|---:|---:|---|---:|
| 101 | 100 | split, roots 46 and 49, orders 100 and 50 | 100 |
| 103 | 34 | irreducible quadratic | 1326 |
| 107 | 53 | irreducible quadratic | 11448 |
| 109 | 27 | irreducible quadratic | 3960 |

The four clocks together have CRT order 695,752,200. These are the orders of one named overlap operator, not the rational point counts in Littlewood's separate elliptic examples. The decimal comparison is also exact: 89=−11 mod 100 has order 10 on the constant line. However the **full matrix** mod 100 has preperiod 2 and eventual period 120. Mod 4 it is nilpotent of index exactly 2 on the sum-zero space (there M=−4I−2A and the restriction of A mod 2 is nonzero); mod 25 the quadratic mode has order 120, and 10 divides 120.

Replay the scalar and quadratic orders by multiplying pairs representing a+bZ:
```js
const mod=(v,m)=>(v%m+m)%m;
for(const m of [5,25,101,103,107,109]){
 let a=0,b=1,j=1;
 while(a!==1||b){[a,b]=[mod(-32*b,m),mod(a-6*b,m)];j++;}
 let c=89%m,k=1;
 while(c!==1){c=c*89%m;k++;}
 console.log(m,k,j);
}
```

## Which 3+1 graph is meant?

The [Berggren construction](https://www.numdam.org/item/10.5802/aif.3522.pdf#page=12) gives a genuinely ternary rooted tree of primitive triples: one parent and three children at an interior vertex of the underlying degree-four tree. If the parent and children are made a tetrahedral block and adjacent blocks share their common parent/child vertex, the unrooted block graph has degree six at every nonroot, not degree two. If the **three sibling ports** are instead oriented as a directed triangle and the parent is marked, the local rotational symmetry is C₃. On the abstract rooted depth-h tree (forgetting numerical triple labels), these decorations give an iterated C₃ wreath group of order 3^((3^h−1)/2): select one rotation independently at each internal node. On the leaves it contains a ternary adding-machine cycle of length 3^h. The finite degree-two clock is that chosen orbit, not the edges of the tree or of the tetrahedral block graph. These are distinct models; the Petersen graph itself remains the standard cubic Moore example at diameter two.
