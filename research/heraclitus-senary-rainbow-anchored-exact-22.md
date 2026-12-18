# Six-symbol rainbow menus with a common cut need exactly 22 coordinates

Extend the [anchored three-to-five-symbol result](https://github.com/eliottcassidy2000/math/blob/2a8018e18c1f6037294d81ac1bff94d0de5d9805/research/cauchy-rainbow-menu-anchored-widths-three-four-five.md) beyond the [exact unrestricted quinary width ten](https://github.com/eliottcassidy2000/math/blob/ccd2bc625aab5dfd58e15d14ec621653cb140804/research/quinary-rainbow-menu-exact-ten-matching-shell-argument.md). For the six-symbol model on eleven menus, **22 balanced coordinates are necessary and sufficient if their perfect matchings all cross a fixed cut**. Without a common cut, the lower bound here is **16**; this does not determine the unrestricted width.

This is a specific perfect hash family problem (see [Dougherty and Colbourn's formulation](https://scispace.com/pdf/perfect-hash-families-the-generalization-to-higher-indices-304knzm7gw.pdf#page=1)): each six-set of menus needs an injective coordinate.

## The middle shell and one point force 22

On the common cut, each matching is a permutation of six points from its left shore to its right. Any balanced cut is serviced exactly when the permutation takes the specified left subset to the complementary specified right subset of the same size. In particular, for each fixed left triple, its images across the family must cover all twenty right triples. Fix a right point x, and let a_1≤…≤a_6 be the numbers of permutations sending each of the six left points to x, sorted. For **every** three left points the sum of their entries must be at least ten: exactly ten right triples contain x. Hence a_3≥4, so the top three contribute at least twelve, and the bottom three at least ten. Their sum is the number of permutations. This proves 22, improving plain middle-shell capacity 20. More generally, on two shores of size 2k, writing B=binom(2k−1,k−1), the same argument gives anchored width at least B+k ceil(B/k).

For 22 the sorted point counts must be (2,4,4,4,4,4) or (3,3,4,4,4,4), since the top three must all equal four and the bottom three sum ten. Thus the entrywise deficits from four form a nonnegative integer matrix with row and column sums two, and decompose into two perfect matchings as alternating even cycles (allowing doubled edges).

## Unrestricted lower bound 16

Complement-equivalent cuts of K12 number 462. A balanced coordinate covers 32. An unbalanced coordinate covers at most 24: the two most balanced class profiles on eleven menus into six symbols give capacities 32 and 24, and smoothing unequal classes increases the product. If fifteen coordinates worked with b balanced, their redundancy D among the balanced coordinates would satisfy D≤8b−102. Any two perfect matchings share a cut by alternating-cycle coloring; hence D≥b−1 when b>0, forcing b=15 (b=0 fails capacity). Now D≤18. If the largest multiplicity is h, summing pair incidences gives 105≤hD/2, so h≥12. If h<15, one h-fold cut leaves at most 19−h units of redundancy to cover h(15−h) crossing pairs of matching labels. Each unit can cover at most 15−h such pairs, since a cut using i inside labels and j outside covers ij≤(15−h)(i+j−1). This is impossible, so all matchings cross one cut. The anchored lower bound above finishes the contradiction. Padding shorter lists shows they too are impossible.

## Exact attaining certificate for the anchored case

The permutation rows are zero-indexed. Pair left vertex i to right vertex 6+row[i]. The verifier goes through all 462 cuts with vertex 11 excluded from the chosen shore.

```js
const P=[[4,1,5,3,0,2],[4,3,0,5,2,1],[2,0,4,5,3,1],[1,5,2,3,4,0],[1,0,5,2,3,4],[5,4,3,0,2,1],[4,2,5,3,1,0],[0,3,5,2,1,4],[3,2,4,5,1,0],[3,1,4,0,5,2],[5,0,2,3,4,1],[4,2,1,5,0,3],[1,5,3,4,2,0],[0,4,1,2,3,5],[5,3,0,1,2,4],[5,2,3,1,0,4],[3,5,0,1,4,2],[0,3,2,4,1,5],[0,5,4,1,3,2],[3,1,0,2,4,5],[1,0,2,4,5,3],[2,1,3,4,0,5]];
let n=0;
for(let m=0;m<2048;m++){
 if(m.toString(2).split("1").length!==7)continue;
 if(!P.some(r=>r.every((v,i)=>((m>>i)^(m>>(6+v)))&1)))throw Error("uncovered cut "+m);
 n++;
}
if(n!==462||P.length!==22||P.some(r=>new Set(r).size!==6))throw Error("bad certificate");
```

The result is a menu-level combinatorial bound, not prime-phase realization.
