# Coupling unchanged rows and columns in a Moore-57 grid trade

The [30-line argument](https://github.com/eliottcassidy2000/math/blob/71a685cbeaf13afac3735a4b643bb2c26000e490/research/moore57-grid-trades-at-least-thirty-lines.md) counts cancellations on unchanged rows or on unchanged columns, one axis at a time. Both axes actually spend the same cells. This gives the following necessary support region for two different completions of the *same* labeled edge-rooted grid. Assume R≤C after transposing if necessary:

| Changed rows R | Smallest C not excluded by this test |
|---:|---:|
| 30 | 47 |
| 31 | 38 |
| 32 | 34 |
| 33 or more | R |

In particular **R+C≥66**. A trade with 30 changed rows and even one unchanged column changes **all 435 row matchings**, not just 420. At (R,C)=(30,47), each affected row has at most 29 changed cells. None of these necessary bounds asserts that the indicated support pairs occur. This is a trade between two valid grids, not the separate count of matchings mixing colors in one grid.

## The common rectangle budget

Let B,B' be the two adjacencies and D=B'−B. Their common square equation gives B'D+DB+D=0. Choose any changed cell v and let P be its gained neighbors and M its lost neighbors. Both sets have size s, use the same s rows and the same s columns, and are disjoint transversals on those s lines. Put U=56−R and V=56−C. A cell w on any unchanged row or column is unchanged, so the matrix identity says it has equally many B'-neighbors in P and M. For w≠v it has at most one in P by absence of 4-cycles in B'; it has at most one in M by absence of 4-cycles in B, since adjacencies at w agree.

Fix p in P. It has one distinct B'-neighbor on each of the U unchanged rows and exactly one on each of the V unchanged columns. Write X_p and Y_p for these two sets. Each member of either set is paired to one common neighbor m∈M. No two members can use the same m, by absence of 4-cycles in B'. The m in p's own row and the m in p's own column are distinct and both unavailable: such pairs already have a common parent outside the grid. Therefore |X_p∪Y_p|≤s−2, giving

    |X_p∩Y_p| ≥ max(0,U+V−s+2).

These intersections occupy the U×V rectangle of cells whose row and column are both unchanged. They are disjoint for different p∈P, again because a w≠v has at most one gained neighbor. Thus for **every changed cell**,

    s max(0,U+V−s+2) ≤ U V,     max(U,V)+2 ≤ s ≤ min(R,C)−1.

This is where the two separate axis bounds strengthen. For example with R=C=30 and s=28, the lower count would be 28·26=728 in a 676-cell rectangle. Even s=29 would need 725 cells. Neither can work. For U≥V the displayed inequalities imply (s−U)V≤s(s−U−2), hence V≤s−2s/(s−U). The right side increases in s on s>U (its derivative is 1+2U/(s−U)²). Use s≤R−1 to get the table. For R=30 with V>0, s=28 would give 28V≤26V, impossible. Hence s=29 at every changed cell. Every such cell changes its matching to all 29 other affected rows, so every one of the binom(30,2) blocks changes.

## Pointwise saturation and changed-cell counts

When R=30,V>0, the matchings send the changed sites in each affected row precisely to the changed sites in each other affected row. Indeed both the lost and the gained neighbor are changed. Thus all these rows have the same number a of changed cells. For a fixed rectangle cell w, let X_w be its changed neighbors in the shared adjacency at w. There are at most 30. It mediates a gained/lost pair for exactly 29|X_w| changed centers v: count gained neighbors of each member of X_w, using the same disjointness at w. Double-counting the visits to the rectangle gives
```
30 a · 29 (V−1) ≤ (26 V) · 29 · 30.
```
For the endpoint C=47, V=9 and hence a≤floor(234/8)=29. Also at this boundary, for each changed center v all but at most two of the 234 unchanged-rectangle cells mediate a gained/lost pair, since the lower count is 29·8=232. This is a further pointwise check on possible equality charts. At (R,C)=(32,34) the same count starts at 31·17=527 out of 528, and every changed center has s=31. These are compatibility constraints, not constructions.

## Finite arithmetic control

The following enumerates the stated integer consequences of the rectangle inequality. The mathematical bound itself is the injective count above, not a computation on a hypothetical graph.
```js
const allowed=(R,C,s)=>{
 const U=56-R,V=56-C;
 return s>=Math.max(U,V)+2 && s<=Math.min(R,C)-1 &&
        s*Math.max(0,U+V-s+2)<=U*V;
};
const mins=[];
for(let R=30;R<=33;R++){
 let ans=[];
 for(let C=R;C<=56;C++)for(let s=1;s<=55;s++)if(allowed(R,C,s))ans.push([C,s]);
 mins.push(ans[0][0]);
}
if(mins.join()!=="47,38,34,33")throw Error("trade boundary");
if(allowed(30,47,28)||!allowed(30,47,29)||!allowed(32,34,31))throw Error("equality arithmetic");
```

Three scoped parallels: the [local two-row contrast code](https://github.com/eliottcassidy2000/math/blob/aeda1ee58722e7bb875c594968696687903298f9/research/moore57-edge-grid-two-row-contrast-distance.md) distinguished sufficient marginal reads from jointly feasible pencils; the [exact grid Smith test](https://github.com/eliottcassidy2000/math/blob/6eb957ddcd61165b6bedd89167f8ede1f202c907/research/weil-moore-57-edge-grid-exact-smith-and-transversal-lattice.md) retains the two marked axes in a different, integral linear invariant; and the [overlapping cyclic-interval test](https://github.com/eliottcassidy2000/math/blob/9adaa6b7600b5e8833e26b2fba81ca56e2eeade7/research/weil-gilbreath-overlapping-arc-reports-exact-tariff.md) illustrates why reports from a common window should share their boundary variables. There is no transfer to actual prime gaps or to the existence or nonexistence of a first Moore grid.
