# The all-affected 36-link boundary forces one odd unicyclic component

**PROVED, conditional on a degree-57 Moore graph.** In a balanced rooted marking, suppose all 57 branches participate and there are exactly 36 mixed matchings. Start from the four possibilities in the [named-rank census](https://github.com/eliottcassidy2000/math/blob/4825a94ed6d05c01d3bd3c9122c01c5bfb309fa2/research/moore57-36-seam-all-affected-rank-census.md). The only surviving possibility is **one 15-vertex unicyclic component whose cycle is odd, plus 21 isolated pairs**. The unicycle is not the pure 15-cycle; no two leaves share a parent, and any leaf whose parent has degree two must be two steps from a vertex of degree at least four. This does not assert realizability or nonexistence at unrestricted rank.

## A common parent cannot host two mixed leaves

Let a,b be two degree-one vertices of the mixed-support graph with common parent j. The direct route a→b and every two-step route other than the one through j are clean, because a,b have no other mixed neighbors. The last route must also be clean: the correlations in the 56-route pencil sum to zero, and 55 values ±1 cannot be canceled by one strict intermediate value. Consequently the two sign words carried from a,b to j agree up to sign. Their projected leakage vectors at j agree up to that same sign. Since the leakage columns from a and b are supported only at j, there is a nonzero kernel vector of G supported on a,b with coefficients ±1.

On each isolated-pair vertex i the Gram matrix G=L*L has the common positive eigenvalue g by the commuting compression identity. Hence A e_i lies in the g-eigenspace and is orthogonal to the kernel vector just found. Its a,b entries are clean signs; they must be proportional by a fixed sign for all such i. But at least 38 isolated-pair vertices occur in all the [surviving profiles](https://github.com/eliottcassidy2000/math/blob/4825a94ed6d05c01d3bd3c9122c01c5bfb309fa2/research/moore57-36-seam-all-affected-rank-census.md), and the clean comparison columns at a,b have inner product of magnitude at most 56−q over any q such vertices, by the full route identity. Proportional sign columns would give magnitude q>56−q, contradiction.

This immediately removes every three-vertex path, the four-vertex star, and the proposed 4+13 tree (at least ten leaves lie on the 13-vertex shore, but only four possible parents).

## The four-vertex path is also impossible

Each of its two shores has two vertices. On either shore, the two comparison columns from the isolated-pair vertices are not proportional, so the g-eigenspace fills the shore. The Gram block has no off-shore entries (two vertices on opposite shores cannot share a mixed neighbor). Thus G on the path is gI. But a leaf's lone mixed edge already contributes all g of its diagonal weight. Its parent has another mixed edge, contributing positive weight beyond g, contradiction. This leaves only the single 15-vertex unicyclic profile from the census.

## An even cycle would split the trace too far

If that unicyclic component is bipartite, its shores have sizes a and 15−a with 2≤a≤7, and q=42 isolated-pair vertices. On each shore of size n, the clean comparison columns are sign vectors with no two proportional. The rank of their span is at least 1+ceil(log2 n), since projection to a suitable set of independent coordinates injects sign lines into the rank-dimensional cube modulo overall sign. For n=3 the rank is three: a third sign vector in the span of two nonproportional sign vectors must be parallel to one of them (check the coordinates where the two signs agree and where they disagree). Hence the perpendicular projection on a shore of size n has rank at most n−minRank(n).

On a shore of size n with perpendicular rank k, the [centered trace charge](https://github.com/eliottcassidy2000/math/blob/390728d4c19b340d53296fe75ff3d1fff8d5212e/research/moore57-all-affected-at-least-thirty-five-mixed.md) is at most k/2+√(k(n−k)(n−1)). The two shores have zero off-shore Gram, so their charges add; isolated pairs contribute zero to this perpendicular trace. In every one of the six shore splits their combined charge is less than 26, below the required 57/2. The exact conservative check below rounds each square root *up* to the next half-integer and checks it still beats 57/2. Therefore the unique cycle is odd.

```js
function dblCharge(n){
 const r=n===3?3:1+Math.ceil(Math.log2(n));
 let z=0;
 for(let k=0;k<=n-r;k++){
  const m=4*k*(n-k)*(n-1);let t=0;while(t*t<m)t++;
  z=Math.max(z,k+t);
 }
 return z;
}
for(let a=2;a<=7;a++)if(dblCharge(a)+dblCharge(15-a)>=57)throw Error(a);
```

## The odd unicycle needs a branch point

For a vertex v of the unicycle, let t(v)=Σ_(j adjacent to v)(deg(j)−1) in the mixed-support graph. Its row in G−gI can have at most 1+t(v) nonzero entries, because off-diagonal Gram entries require a common mixed neighbor. Each such row annihilates all 42 clean comparison rows from isolated-pair vertices. Any at most three distinct comparison columns are independent by the sign argument above. Therefore
```
t(v)≤2  implies  the entire row of G−gI at v vanishes.
```
For a pure 15-cycle this holds everywhere. Then G=gI on all 57 sign lines and A satisfies its rational quadratic with discriminant (10829+(14−e)²)/49, where e is the exchange count of an isolated pair. The numerator lies strictly between 104² and 105² for every 1≤e≤14. An irreducible quadratic cannot act on a rational space of odd dimension 57. This excludes the pure cycle.

If a leaf a has a degree-two parent j, its row vanishes by the same test, so their one edge contributes exactly g to a's diagonal. As j has another mixed edge its own diagonal is strictly greater than g; therefore t(j)≥3. If c is the other neighbor of j, t(j)=deg(c)−1 because a is a leaf. Thus deg(c)≥4. Both restrictions use the labeled sign comparisons, not just the adjacency spectrum.
