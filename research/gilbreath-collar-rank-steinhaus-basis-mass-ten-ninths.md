# The terminal collar contains two full-rank Steinhaus ribbon banks

The [adjacent-row mass floor](https://github.com/eliottcassidy2000/math/blob/30a5dccc0ee57312d9b56ed0748d389128684b7d/research/gilbreath-cross-row-collar-mass-fourteen-over-thirty-three.md) uses nonempty residue columns. The single-column borrow calculation actually implies those low columns are **linearly independent before any unfolding**. This forces a much larger mass and allows an exact transfer of Brunat–Maureso's Steinhaus triangle weight classification.

Keep the [anchored terminal setup](https://github.com/eliottcassidy2000/math/blob/553ccdf342bafe22a2dbc7088467ec8948597472/research/gilbreath-terminal-collar-anchor-rank-forces-mixed-parity.md). In a row e let n=s−e=P h+n₀ and let W=min(n₀+1,P−e). For each low u<W, let v_u be the corrected terminal bits at physical addresses Pv+u for 0≤v≤h. The matrices with columns v_u have rank W. Indeed the [borrow-only calculation](https://github.com/eliottcassidy2000/math/blob/c81ad002742e13a0938117affe4c2bcd6511bd99/research/gilbreath-terminal-collar-single-column-borrow-and-residue-budget.md) says low unfolded column u receives only impulses at those addresses. For j=Pv+u and x=Pq+u, their high coefficients are exactly
```
I_j(x) = binom(q,v) binom(q−v−1,h−v) mod 2.
```
Here the low first factor is 1, the borrow leaves low entry P−1 in the second, and n−j has high part h−v because u≤n₀. This high transform of v_u is the *same* for every low u. Its actual anchored unfolded columns are independent; hence the v_u were independent already.

Write K=1+(s mod P) and C=P−K. At the start of the early shrinking triangle (row 0) and the late one (row K, if nonempty), respectively W=K,C. Each anchor-block row of the low ribbon matrix evolves across its triangle by the Steinhaus forward difference within that block, without another wrap or borrowing a value from a neighboring block. This follows simply because each successive triangle width shrinks by one. Full column rank gives W independently chosen binary top tapes among the anchor blocks. Therefore the actual odd mass in the triangle is at least the minimum total Steinhaus weight of a basis of W top tapes. No phase-independence assumption is made.

## An explicit lower bound on basis weight

Every nonzero binary triangle of width W has weight at least W: take the final nonzero difference row; either all rows are nonzero or that row is a constant one-row, whose length pays for all subsequent zero rows. Thus the basis costs at least W². For a stronger bound let n be the largest even integer ≤W. Keep its first n columns and the corresponding smaller triangle; rank is still n. For n≥12 use [Brunat and Maureso, *Small and Large Weights in Steinhaus Triangles*](https://arxiv.org/pdf/1707.06698), Theorems 4.4, 5.6 and Proposition 6.8. The three minimum tapes have weight n; the next class costs 3n/2−1; the listed third-tier candidates C cost at least 2n−4; outside those named classes every nonzero tape costs at least 2n−2. Moreover the six second-class candidates fall into three pairs differing by minimum tapes (alternating complements, and an endpoint delta on each side). The six C candidates likewise fall into three such pairs (the period-four complements and the two endpoint corrections). Thus the first class spans at most three; the first two at most six; the first three named classes at most nine. Among n independent tapes the cost is bounded below by
```
3n + 3(3n/2−1) + 3(2n−4) + (n−9)(2n−2)
 = 2n²−13n/2+3.
```
Let B(W) be the maximum of this bound (when n≥12) and W², with B(0)=0. It has leading term 2W². The small W case uses the elementary bound.

## Actual-prime consequence

The ordinary high-hole requirement still supplies Σ_(t=1)^K max(0,C−t) odd entries in *other columns*, without double-charging the low ribbon. Only the corrected last entries in the early triangle can lose actual mass, at most εK. Thus total actual odd mass in the P clipped terminal row sections is at least
```
B(K)+B(C)+Σ_(t=1)^K max(0,C−t)−εK.
```
The leading minimum is (10/9)P²: for K≥C minimize 2K²+(5/2)C²; the alternative K≤C has leading minimum (9/8)P². At the [actual P=4096 prime width](https://github.com/eliottcassidy2000/math/blob/f88fb18faac5f9f026892129ed70f0a6b542eacd/research/gilbreath-collar-4096-newest-pivot-sliding-alignment.md), the explicit finite bound is **18,597,457** actual odd cells for an even failure and **18,595,182** for an odd one, both minima at C=1821. This is a constraint on a hypothetical sufficiently late failure. It is not a bound on all wall heights, and a complementary upper bound on such mixed collars is still needed.

```js
function B(w){const n=w-w%2;return n<12?w*w:Math.max(w*w,2*n*n-13*n/2+3);}
for(const eps of [0,1]){const P=4096;let v=[Infinity,0];
 for(let C=0;C<P;C++){const K=P-C;
  const H=K>=C?C*(C-1)/2:K*C-K*(K+1)/2;
  const z=B(K)+B(C)+H-eps*K;
  if(z<v[0])v=[z,C];
 }
 console.log(eps,v);
}
```

### The same rank constraint forces a late last-black index

Write s=P H+K−1. At row 0 each of the K independent ribbon columns has exactly H+1 entries. At the start of the second triangle (row K when C>0) its C independent columns have exactly H entries, since s−K=P H−1. Thus H≥max(K−1,C) (with C=0 allowed). Minimizing P·max(K−1,P−K)+K−1 over K=1,…,P for even P gives
```
s ≥ P²/2 + P/2 − 1.
```
The two nearest cases K=P/2 and K=P/2+1 both have H≥P/2; the first gives the smaller s. At P=4096 the last earlier black depth must therefore be at least **8,390,655**, independent of the parity of the first failure. This concerns the marked last-black depth of a hypothetical first failure in the anchored odd-prime half-gap array, not the observed recurrence of the usual prime-2 wall.
