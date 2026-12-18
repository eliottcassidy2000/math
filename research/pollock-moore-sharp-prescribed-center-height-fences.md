# Sharp depth-two and depth-three height fences for Pollock's positive summands

Start from the [Pollock/Moore separation atlas](https://github.com/eliottcassidy2000/abstract-structures/commit/2430e8d915adfb9c5af918bc0c322303adcd490c) and the [fixed-center minority and span estimate](https://github.com/eliottcassidy2000/math/commit/817a0603dfb39b41ccb22a561ef4bfed5b8cfc6e). A two-slot cubic pairing and a three-slot pairing give genuinely different admissible height fences. The fence below is about **integer size** and is already sharp on infinite families of actual positive sums. It does not show that every integer admits such a sum.

Write F(x)=(x³−x)/6 (the ordinary tetrahedron at index x−1) and O(x)=(2x³+x)/3 (ordinary octahedron at index x). Work respectively with 2k+1=5,7 slots. Take an integer center C and integer cap 1≤R<C−1. If every xᵢ lies in [C−R,C+R] and Σxᵢ≤(2k+1)C−1, the exact maximum sum is
```
 tetrahedra: 5F(C) + 2 C R² − C(C−1)/2,
 octahedra:  7O(C) +12 C R² − (2 C²−2 C+1).
```
For either family the maximizing indices have k copies of C−R, k copies of C+R, and one copy of C−1, up to permutation.

Indeed, monotonicity first moves the total index sum up to the displayed cap. A convex integer function is maximized at a tuple with at most one coordinate strictly between endpoints: when two are interior, transfer one unit from the smaller to the larger. Strict convexity on the positive range makes this a strict gain. Among the 2k endpoint entries the deviations have an even multiple of R as their sum. To attain total deviation −1 with the last entry of magnitude at most R, that sum is zero, except that at R=1 the endpoint tie gives the same multiset. Pair the extremes. The identities are
```
 F(C+R)+F(C−R)−2F(C) = C R²,
 O(C+R)+O(C−R)−2O(C) = 4 C R².
```
More generally an exact deficit r in the index total, for 1≤r≤R, has the same proof with last entry C−r, so subtract exactly F(C)−F(C−r) or O(C)−O(C−r).

## Infinite families whose optimal prescribed-center radius is exact

- Five tetrahedra: take C=4R² and N=5F(C)+C/2. The fence is attained by the stated five positive indices.
- Seven octahedra: take C=6R² and N=7O(C)+2C−1. The fence is attained by the stated seven positive indices.

In either case the minimum possible maxᵢ|xᵢ−C| is R, even when searching all representations, not only paired ones. Higher index totals are impossible: the minimum cost at total (2k+1)C+1 is the balanced tuple with only one C+1. At equal total (2k+1)C the first positive height above the all-C tuple is C or 4C, respectively. To see this, repeatedly rebalance the largest and smallest coordinates until all equal. Convexity strictly decreases the sum and the last nonbalanced tuple has one C−1 and one C+1. Both of our targets are below that first height, so every witness has smaller total. The exact fence excludes cap R−1. Shorter representations may be padded by zeros if desired; a padded zero already has distance greater than R. This is an exact prescribed-center radius rather than the free-center span measured in the [Petersen hexagon result](https://github.com/eliottcassidy2000/math/commit/b9993b136b1ba1f2cc2b2369afcbc6ad32700612).

## Fixed-row-sum scarcity all the way toward the quadratic height scale

There is also a stronger elementary bound on the number of targets produced at exactly the maximal index total. For deviations dᵢ=xᵢ−C summing to zero, write Y for the permitted height above the all-C tuple. Since dᵢ≥−C, the cubic terms cannot cancel too much:
```
 D_T = (C/2) Σdᵢ²+(1/6)Σdᵢ³  ≥ (C/3)Σdᵢ²,
 D_O = 2C Σdᵢ²+(2/3)Σdᵢ³      ≥ (4C/3)Σdᵢ².
```
The first 2k coordinates determine the last. Therefore for Y≥C there are O((Y/C)^k) distinct heights in [1,Y] at this fixed index total (by counting bounded lattice coordinates). For tetrahedra this improves the previous shell count O((Y/C)^(5/2)) to O((Y/C)^2), and gives a zero-density set of available heights for Y=C^(2−ε). For octahedra the bound is O((Y/C)^3), giving zero density for Y=C^(3/2−ε), with 0<ε<1/2. In these windows larger index totals are ruled out by the cost of increasing one balanced coordinate. Consequently almost every height there, **if represented**, requires moving the integer row sum below its maximal convexity bound.

This is the transferable part of the Moore comparison: count the available independent addresses before treating the positive height range as covered, and keep the two versus three symmetric channels distinct. The analytic [seven-octahedral tail](https://arxiv.org/abs/1509.04316) and the open [five-tetrahedral target](https://conjectures.io/problems/pollocksconjecture-pollock-tetrahedral) remain different from these exact finite fences.

## Small exact replay

```js
const F=x=>(x**3-x)/6, O=x=>(2*x**3+x)/3;
for(const [k,g] of [[2,F],[3,O]])for(let C=6;C<=11;C++)for(let R=1;R<=3;R++){
 for(let r=1;r<=R;r++){
  let best=-Infinity;
  function go(i,from,s,y){
    if(i===2*k+1){if(s===-r)best=Math.max(best,y);return;}
    for(let d=from;d<=R;d++)go(i+1,d,s+d,y+g(C+d));
  }
  go(0,-R,0,0);
  if(best!==k*(g(C-R)+g(C+R))+g(C-r))throw Error([k,C,R,r]);
 }
}
for(let R=1;R<=10;R++){
 const C=4*R*R, B=6*R*R;
 if(2*(F(C-R)+F(C+R))+F(C-1)!==5*F(C)+C/2)throw Error("T");
 if(3*(O(B-R)+O(B+R))+O(B-1)!==7*O(B)+2*B-1)throw Error("O");
}
```
