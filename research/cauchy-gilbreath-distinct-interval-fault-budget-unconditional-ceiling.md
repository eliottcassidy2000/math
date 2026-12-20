# Distinct interval reports: the exact law through the finite maximum distance

In the ten-test fixed-prefix row-161 fixture, N=2,097,152 half-gaps and N+1 possible cut layers, let D=2t+e+1 for up to t wrong replies and e announced erasures. The exact fixed budget using distinct intervals is

    2D                for D=1,2;
    3D−3              for 3≤D≤9;
    4D−12             for 10≤D≤N;
    impossible       for D>N.

This removes the neutral-singleton-anchor condition from [Shannon's distinct-interval theorem](https://github.com/eliottcassidy2000/math/blob/cedc9fe5852cf9a27e8a8a401c8e5893c6eccba8/research/shannon-gilbreath-distinct-interval-mixed-fault-sharp-triangle-core.md). In the construction below the extra anchor layers may have arbitrary displacements. As before, this certifies the observed row, not identification for every tape.

## Why moving anchors are safe

Use the named triangle A,C,B and the three interchangeable spare cuts E₁,E₂,E₃ of the linked replay. The only premises needed are:

1. The true-normalized residues at A and at C,B lie respectively in {0,−2} and {0,+2} modulo 3. Thus a moved triangle is a nonconstant triangle.
2. If the triangle is true and *any* Eᵢ is true, the exact replay certifies the target. Thus every bad tape with a true triangle moves all three spare cuts.
3. An interval half-gap sum matches the reference modulo 3 precisely when its endpoint displacement residues are equal. This relation is valid at any additional layer, singleton or not.

For D=1,2 keep the original matching and four-cycle banks. For each D≥3 pick D−2 distinct anchor layers outside the triangle. Include min(3,D−2) of the three spare cuts; all other anchor choices are arbitrary. Query the triangle and all three intervals from each anchor to its vertices. The number of distinct intervals is 3D−3.

If any triangle vertex moves, there are already two unequal triangle edges. Each anchor, **whatever its displacement**, has at least one unequal comparison to a nonconstant triangle. This gives 2+(D−2)=D. If the triangle is true but the row is bad, the included E cuts contribute 3 min(3,D−2) unequal comparisons. That is at least D up to D=9.

For D≥10, pick D−9 of the arbitrary anchors (not among the three E cuts), and add their intervals to E₁. In the only remaining case, where the triangle is true and all E cuts move, each of these anchors pays for one additional disagreement in one of two ways: if its displacement differs from E₁, the newly added interval disagrees; if it is equal to E₁, it is nonzero, so its **old** comparisons to the triangle disagree. These old comparisons had not been charged in the initial nine, which only used the spare cuts. Distinct added anchors have disjoint charged edges. Hence the distance is at least 9+(D−9)=D. The count is 3D−3+D−9=4D−12.

There are exactly (N+1)−3=N−2 layers outside the triangle. Thus the construction is feasible at every D≤N, including D=N, and does not need an estimate on how many of those layers are frozen by the wheel. Accept a transcript only if the non-erased word is within t disagreements of the true word; this is equivalent to the usual distance-D criterion for certification.

## Matching lower bounds and impossibility

Shannon's four actual bad tapes move cut ranges A, [E₁,E₃], C, B, disjoint. Every tape must differ from the reference transcript at least D times. Each interval has two endpoints, giving the earlier 2D bound. The three singleton witnesses demand D incidences apiece, and only three distinct intervals can pay twice toward the singleton tally, so at least 3D−3 intervals touch the triangle. No more than nine of those intervals can reach the E range. For D>9 at least D−9 additional intervals are required outside this tally. These arguments allow even exact numerical interval sums.

Finally a singleton witness differs from the reference only at intervals incident to its unique cut. There are exactly N such intervals in the entire finite universe. No higher distance is possible without repeating an interval or adding a different instrument.

## Independent abstract replay

The following test includes every residue of the nonneutral anchors modulo 3, not just frozen or reachable ones. It checks the large-budget extension at D=10 with five arbitrary anchors and one extra edge.
```js
for(const a of [0,1])for(const c of [0,2])for(const b of [0,2]){
 const T=[a,c,b];
 for(let e=0;e<8;e++) {
  const E=[0,1,2].map(i=>(e>>i)&1);
  if(T.every(x=>x===0)&&E.some(x=>x===0))continue;
  for(let x=0;x<243;x++){
   const H=Array.from({length:5},(_,i)=>Math.floor(x/3**i)%3);
   let z=0;for(let i=0;i<3;i++)for(let j=i+1;j<3;j++)z+=+(T[i]!==T[j]);
   for(const h of [...E,...H])for(const v of T)z+=+(h!==v);
   z+=+(H[0]!==E[0]);
   if(z<10)throw Error("nonneutral anchor failed");
  }
 }
}
```

Archive transfers: [relative phase at a cut](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/cross-fold-seams/README.md) suggests treating sums as pair differences, not new absolute coordinates; [four-corner inverses](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/cross-fold-seams/dyadic-four-corner-periodic-inverse.md) keep the endpoints named so duplicated incidences can be charged exactly; [rooted joint switch checks](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/joint-switch-legality/README.md) separate a globally admissible configuration from its projections. Here the disjointness of the added-edge charges replaces the frozen-anchor hypothesis; none of these analogies proves prime adjacency or infinite renewal.
