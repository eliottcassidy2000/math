# The triple reader forces at least 112 matching-edge replacements

2026-12-10. Extends the [broken-table support](gauss_moore57_minimum_29_broken_matching_tables_20261210.md) and [31-table refinement](gauss_moore57_31_broken_tables_anticommutator_20261210.md) in the marked-edge degree-57 chart. This is a conditional distance bound from any actual Moore matching bank to any eight-symbol triple-preserving comparison bank in that chart. It allows a different comparison permutation in every table. No Moore completion is exhibited.

## The real triple code has distance at least 22

Let W consist of the 56 coordinates f(T)=Σ_(i in T)u_i for triples of eight symbols, with Σu_i=0. Write Q=Σu_i² and R=Σu_i⁴. Then
```
Σ_T f(T)²=15Q,   Σ_T f(T)⁴=12Q²−9R.
```
The first identity follows by counting points and pairs in triples. For the second, a symmetric quartic on the zero-sum hyperplane is a linear combination of Q² and R by the power-sum basis. Testing u=(1,−1,0,…,0) and (1,1,−1,−1,0,…,0) gives respectively fourth moments 30 and 156, hence the two coefficients displayed.

If some triple coordinate is zero, those three u_i sum to zero, and the other five do too. If the squared norms on the two sides are a,b, the three-slot fourth moment is exactly a²/2 (expand the zero-sum identity), and the five-slot fourth moment is at least b²/5. Thus R≥Q²/7, with equality requiring a:b=2:5 and five equal squared magnitudes. Five equal nonzero magnitudes cannot sum to zero with real signs, so R>Q²/7 for a nonzero codeword with a zero coordinate. By Cauchy–Schwarz the nonzero coordinate count is then
```
≥ (15Q)²/(12Q²−9R) > 21.
```
A word without a zero already has weight 56. This bound need not be the exact minimum.

## Read a sparse mismatch before projecting

Use B, Π, K=BΠ−ΠB, and the touched branch set S, |S|=s≤56, from Gauss's proof. The commutator identities give CK=0 for the outside tables, which preserve the respective triple spaces. Fix a touched branch j and a reader vector x∈W_j. In each broken table ij let P_ij be the genuine matching, Q_ij its comparison preserving W, and set δ_i=(P_ij−Q_ij)x. Its support is contained in the set of differing output positions. For this input K_ij x=(I−Π_i)δ_i. One can choose x to make some δ_i nonzero, since some P_ij fails to carry W_j onto W_i.

For each outside branch o, CK=0 now says the **unprojected** sum of transported spikes
```
Σ_i P_oi δ_i
```
lies in W_o. If m is the number of matching replacements incident to j across its broken tables and m<22, the sum is supported on at most m positions, so the triple code forces it to vanish.

Fix a nonzero spike in one δ_i. A particular nonzero spike from any other branch can occupy the same slot as this spike in at most one outside branch. Two coincidences would be a square. If 57−s>m−2, some outside branch therefore isolates the spike: at least two output positions were changed in its own table, and all other tables collectively supply at most m−2 potential colliders. Its nonzero value contradicts the zero sum. Thus every touched branch requires
```
m ≥ min(22, (57−s)+2).
```
Unlike a global Frobenius norm, this bound depends on the minimum support of the incidence code and on the placement of the actual mismatches.

## Global distance

The earlier minimum degree bound gives k_j≥max(ceil(56/(s−1)),3 if s≤38 else 2), and m≥2k_j because two distinct permutations cannot differ at a single position. The earlier small-panel argument gives s≥10. Sum the stronger incident bound and divide by two. This charges only broken tables; any edits within preserving ones only add to the answer.
```js
let best=Infinity,at=[];
for(let s=10;s<=56;s++){
 const l=Math.max(Math.ceil(56/(s-1)),s<=38?3:2);
 const bound=Math.ceil(s*Math.max(2*l,Math.min(22,59-s))/2);
 if(bound<best){best=bound;at=[];}
 if(bound===best)at.push(s);
}
if(best!==110||String(at)!=="10,55")throw Error("matching distance");
console.log({best,at});
```
The new lower bound is 110 matching-edge replacements (220 in the undirected symmetric difference between matching banks). It does not show there are more than 32 broken tables, since it charges actual changes rather than merely nonpreserving tables.

## Addendum: the two equality rails raise the bound to 112

At s=10 a touched branch actually needs m≥23. If m=22 and every outside
branch has a collision between transported mismatch positions, then every
transported sum is supported on at most 21 positions and hence vanishes.
The same isolation argument (47 outside branches versus at most 20 other
spikes) contradicts this. Thus some outside branch transports all 22
mismatch positions to distinct slots.

At that branch the map from the input W_j to W_o is supported on a fixed
22-set. Its rank is at most one: two independent words on the same 22
positions could be combined to kill one coordinate, violating distance 22.
At each of the 22 positions the reading is the difference of two
distinct triple coordinates. In point coordinates its coefficient vector
has entries in {−1,0,1}, is nonzero and has sum zero. Rank one makes them
all proportional, hence each is the same vector up to sign. A nonzero
output would be a constant-magnitude word of weight 22.

But any triple codeword with values in {0,±c} for c≠0 has weight a
multiple of 15. Scale by c. Comparing triples with two common points
makes every point-coordinate difference integral. Their common
residue modulo 1 is killed by both 3 (the triple sums are integral) and
8 (the point sum is zero), hence every point coordinate is integral.
Then the sum of squared triple coordinates is 15 times an integer.
Weight 22 is impossible.

At s=55 a touched branch needs m≥6. If m≤5 there are just two broken
incident tables, with edits 2+2 or 2+3. The two-position table produces a
nonzero opposite-sign pair for generic input. The transported sum
vanishes in both outside branches because its support is at most five.
Each sign of the two-position table must meet an opposing sign from the
other table in each outside branch. The other table must therefore provide
at least two spikes of each sign, since a collision with any particular
spike can happen at only one outside branch. But it has at most three
spikes. This is impossible.

Replacing the source bounds at 10 and 55 by 23 and 6, respectively, gives
**112 matching-edge replacements**, with only s=56 left numerically at
equality. That boundary requires all 56 touched branches to be degree two
and all breaks to be transpositions. It is not claimed to be attainable.

```js
let best=Infinity,at=[];
for(let s=10;s<=56;s++){
 const l=Math.max(Math.ceil(56/(s-1)),s<=38?3:2);
 const m=s===10?23:s===55?6:Math.min(22,59-s);
 const v=Math.ceil(s*Math.max(2*l,m)/2);
 if(v<best){best=v;at=[];}
 if(v===best)at.push(s);
}
if(best!==112||String(at)!=="56")throw Error("matching distance");
console.log({best,at});
```
