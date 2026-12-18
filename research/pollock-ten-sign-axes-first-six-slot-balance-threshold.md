# Ten sign axes are necessary and sufficient for a first six-slot balance

A sign menu is an antipodal transversal in {−1,1}^d: choose exactly one sign vector from each pair {v,−v}. A balanced selection is a multiset whose vector sum is zero. In the zero-target Pollock sign model each factor contributes a signed fixed nonzero magnitude, so a balanced selection gives both zero index sum and zero cubic total, and repeated labels can use distinct physical indices in separate periods. This extends the [two-prime signed Ferrers classification](https://github.com/eliottcassidy2000/math/blob/eb9695ce7a61099dfc1a9e7c055d1b3cf7d9d8af/research/pollock-zero-target-half-density-ferrers-crt-classification.md).

**Theorem.** The smallest d for which such a menu can admit a six-term balance but forbid every four-term balance is **10**. More generally, for every k≥2 there is a menu on (1/2) binom(2k,k) axes in which the first nonempty balance has exactly 2k terms. The d=10 lower bound is independent of any exhaustive search.

## Six labels force ten complementary triple partitions

Suppose v_1,...,v_6 belong to a menu, sum to zero, and there is no four-term balance. Consider an unordered partition of the six **named occurrences** into two triples. If on every coordinate the first triple is non-unanimous, its sum w is a sign vector, and the second triple sums to −w. If the menu contains −w, the first triple plus −w balances; if it contains w, the second triple plus w balances. Both are prohibited, and the menu must contain one of the two. Thus every complementary triple partition must be rejected in some coordinate.

At any coordinate, three pluses and three minuses occur among the six named occurrences. That coordinate rejects **exactly one** complementary triple partition: its own plus/minus split. There are binom(6,3)/2=10. Hence at least ten coordinates are needed, even for repeated sign labels. This also explains why any search with fewer than ten axes cannot find a six-term obstruction to a strictly separating hyperplane while still passing the four-term test.

## An all-k construction with no accidental shorter balance

Take 2k labels. Use one coordinate for every unordered complementary partition into k-sets, oriented arbitrarily. Let v_i have sign + exactly when i lies on the chosen positive side of that coordinate. Then sum v_i=0. Their span U has dimension 2k−1, and the **only sign vectors in U are ±v_i**.

To prove this, write a linear combination as sum a_i v_i with sum a_i=0 (subtract the common mean). Its coordinate at the k-set K is 2 sum_(i in K) a_i. Comparing two k-sets that swap indices i,j shows for a sign vector that a_i−a_j ∈ {−1,0,1}, independently of how the two cuts were oriented, since the equations for complements have the opposite sign. Thus the coefficients have at most two levels differing by 1. If j of the coefficients are at the upper level, the possible sums on a coordinate, allowing both orientations of the cut, are 2t−j where t runs from max(0,j−k) to min(k,j). For all of these to be ±1, one must have j=1 or 2k−1. Those coefficient vectors give v_i or −v_i. The identical comparison with all coordinates zero shows all a_i equal, proving the asserted single dependence.

Choose a real linear functional annihilating U and nonzero on every sign vertex outside U, possible by avoiding finitely many proper hyperplanes on U^perp. For k=2, U=R³ and there are no outside vertices: the eight cube vertices are exactly the four pairs ±v_i, so the zero functional suffices. In every case take every sign vertex with positive functional value and take v_1,...,v_(2k) from the zero face. This chooses one sign from each opposite pair. A balanced selection cannot use any positive vertex, and the only relation among the v_i is the all-ones relation. Thus all marked labels must appear equally often in any balance, and the first one uses each exactly once.

For k=3 the coordinates are the ten partitions into complementary partitions into triples of six named labels; the six row labels are literal views on the same ten gates. This is a different carrier from the ten merged tournament nodes or the Petersen two-subsets, but both see the same important distinction between keeping the labels and keeping just the count. In the earlier [three-factor cube](https://github.com/eliottcassidy2000/math/blob/eb9695ce7a61099dfc1a9e7c055d1b3cf7d9d8af/research/pollock-zero-target-half-density-ferrers-crt-classification.md), a parity tetrahedron supplies the k=2 balance. And the [six-factor marginal theorem](https://github.com/eliottcassidy2000/math/commit/6687daa04347575d234a64ad3ed7f1b7de5d8213) keeps actual cubic marks rather than just these coarse signs; the two slot counts must not be identified.

## Small cubes: comparison with halfspaces

Exact enumeration of transversals forbidding four balanced vectors for d=1,...,6 gives 2,4,14,104,1882,94572. These equal the classical affine Boolean threshold counts in dimensions 0,...,5 (homogenize by the final sign coordinate; see [Grigoryants, Counting Boolean threshold functions, Table 1](https://arxiv.org/abs/2612.19464)). Every strict halfspace menu avoids every balance, so equality of counts proves that through six axes the four-term test already forces a strict halfspace. The ten-axis construction does not settle what can happen in dimensions seven, eight, or nine for a first balance of length eight or longer.

A short exact replay uses ternary carry-free pair addresses. For a sign word x let a(x)=sum_i 3^i 1_(x_i=+). A four-balance is detected by opposite addresses a(x)+a(y) and 3^d−1−a(z)−a(w). Overlapping pairs cannot form a balance unless an antipodal pair was selected already. Depth-first enumeration chooses one label from each antipodal pair and rejects opposite pair addresses as soon as they are both present.

```js
for(let d=1;d<=6;d++) {
  const N=1<<(d-1), L=2*N-1, M=3**d-1;
  const adr=Array.from({length:2*N},(_,x)=>
    Array.from({length:d},(_,j)=>(x>>j&1)*3**j).reduce((a,b)=>a+b,0));
  const a=[],cnt=Array(M+1).fill(0);
  function go(i){
    if(i===N)return 1;
    let n=0;
    for(const x of [i,i^L]){
      const v=a.map(y=>adr[x]+adr[y]);
      if(v.some(z=>cnt[M-z]))continue;
      for(const z of v)cnt[z]++;
      a.push(x);n+=go(i+1);a.pop();
      for(const z of v)cnt[z]--;
    }
    return n;
  }
  if(go(0)!==[0,2,4,14,104,1882,94572][d])throw Error(d);
}
```


A constructive check at d=6 does not need the published count. Group the retained menus by coordinate permutations and independent sign changes (adjacent swaps and the six single-axis flips generate the group). There are **21 orbits**, of the following sizes, with a verified integer separating vector at each representative. The representative mask is in the bit convention of the replay above; a bit 1 selects the complemented label. These witnesses also settle smaller d by adjoining unused axes and averaging them out of a separator.
```text
0  12  0,0,0,0,-1,-2
2147483648  384  -1,-1,-1,-1,-1,-4
3221225472  960  0,-1,-1,-1,-1,-3
3758096384  3840  -1,-1,-2,-2,-3,-6
4026531840  960  0,0,-1,-1,-1,-2
3892314112  3840  -1,-1,-1,-2,-3,-5
4160749568  11520  -1,-1,-2,-3,-3,-5
4227858432  5760  0,-1,-1,-2,-3,-4
4261412864  3840  -1,-1,-1,-3,-4,-5
4278190080  160  0,0,0,-1,-1,-1
3900702720  1920  -1,-1,-1,-1,-3,-4
4169138176  11520  -1,-1,-2,-2,-3,-4
4236247040  23040  -1,-2,-2,-3,-4,-5
4269801472  3840  -1,-1,-1,-2,-4,-4
4240441344  1920  0,-1,-1,-1,-3,-3
3900735488  384  -1.5,-1.5,-1.5,-1.5,-1.5,-2.5
4169170944  3840  -1,-1,-2,-2,-2,-3
4236279808  11520  -1,-2,-2,-3,-3,-4
4269834240  1280  -1,-1,-1,-2,-2,-2
4240474112  3840  -1,-2,-2,-2,-3,-3
4240490496  192  0,-1,-1,-1,-1,-1
```
The largest separator coefficient in this convention is 6. For each row, substitute the 32 selected sign vectors and check strictly positive dot products. The orbit sizes sum to 94,572. The table was generated by exact integer updates (at most 62 perceptron updates per representative) and the verification is just the strict inequalities, not a floating-point separation tolerance.
