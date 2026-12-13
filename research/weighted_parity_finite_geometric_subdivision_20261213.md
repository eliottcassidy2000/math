# Exponential savings from pricing a finite subdivision

Consider a path whose endpoint XOR must be read despite e false replies. The price of a component edge is fixed, but it can be replaced by consecutive fresh marked edges with positive prices adding to that price. No new parallel path or new oracle is allowed. [Gauss’s metric-refinement result](https://github.com/eliottcassidy2000/math/commit/feb6de2de4d5a949ca3fe764e337e7b4ea1cca0c) preserves the endpoint distance and fixed cost and gives the adaptive infimum with arbitrarily fine splitting. Here the finite number of pieces has an exact exponential tradeoff.

**Single original edge.** For total price W and exactly n pieces, the optimal adaptive price is
```
(e+1)W + e W/(2^n−1).
```
For e>0 the optimal multiset is uniquely proportional to 1,2,4,…,2^(n−1). For e=0 every subdivision has the same cost. The pieces may be laid out in any physical order; query them from most expensive to cheapest.

**k equal original edges.** Keep all k−1 old internal marks (never combine pieces across them). The optimal price with exactly n≥k pieces is
```
(e+1)W + e W/[k(2^(n−k+1)−1)].
```
An optimum does not spread subdivision evenly: it leaves k−1 original edges alone and splits just one into geometric pieces. If the only objective is a surcharge at most ε, the necessary-and-sufficient count is k−1+ceil(log₂(1+eW/(k ε))) for e>0, subject to the original k≥1. The fixed cost is unchanged at (2e+1)W.

## The proof is a finite address budget

On a path the unknown edge parity bits are independent even when one endpoint label is known, as the other labels can be recovered successively from the edge bits. Their XOR gives the target. The [exact weighted independent-read rule](https://github.com/eliottcassidy2000/math/blob/cf4e0ee172822c66df1375e61a7ba85a28f062d9/research/gilbreath-weighted-adaptive-parity-repeated-reads.md) prices sorted weights by (e+1)W+eD with D=max(w_i−Σ_(j>i)w_j). Build the weights from smallest toward largest and call the mass already built S. The next allowed weight is at most S+D, so the new mass is at most 2S+D. In m steps from zero it is at most (2^m−1)D. Equality forces equality at every step, giving the geometric sequence. This also shows why counting only the maximum weight gives a weaker finite deadline than the adaptive budget itself.

With k equal preserved original segments, no piece exceeds W/k. Remove the k−1 largest pieces: the tail has at least W/k mass, and it has n−k+1 pieces. Its available deficit is still at most D, so the same recursion gives the necessary bound. The construction attains it: the intact pieces have nonpositive deficit because each has at least W/k of later mass, and the geometric tail has the required deficit. Example: on two original edges of price 3 each with four pieces total, put prices 3 on one edge and 12/7,6/7,3/7 on the other. Cost is 6(e+1)+3e/7, rather than 6(e+1)+3e/2 for splitting both into two equal halves.

## Unequal prescribed original lengths

The single-edge optimum is attainable with old marks fixed **if and only if** the integers L_j(2^n−1)/W are positive and their binary supports are pairwise disjoint, where L_j are the original lengths. Indeed the uniquely optimal piece prices correspond to distinct powers of two. A label gets a subset, and its length is the sum of that subset. Conversely such disjoint supports sum to the full n-bit word and specify a valid subdivision.

A general exact feasibility test at proposed D is available even when this equality fails. Build from the tail; choose any word of n original-edge labels. At each occurrence, assign that edge min(its remaining length,S+D), discarding assignments that require more than n actual pieces. For the given word this greedy allocation dominates any other allocation componentwise: increasing the prior mass of each edge and total mass can only increase min(L_j,its prior mass+S+D). A zero allocation can be removed, and any surplus required piece count can be obtained by splitting (operationally this can never increase adaptive cost). Thus existence of such a word that covers all lengths is equivalent to feasibility. Choosing a largest remaining label need not minimize length: with lengths 3 and 4 and D=1 it uses four pieces, while choosing the 3 edge for the first two steps allows pieces 1,2,4. Independently geometric-splitting each original edge gives a simple bound of Σ ceil(log₂(1+L_j/D)) pieces to reach deficit D. The union retains the bound because the final sorted suffix of any piece contains all of its old smaller pieces (ties may be stably sorted).

**Where it transfers.** The [old recursive tournament count construction](https://github.com/eliottcassidy2000/math/blob/7237a27337a0062c2c670a74bf1c57c340023e48/05-knowledge/results/session228_recursive_constructions_20261108/README.md) also uses superincreasing weights, but there they separate count addresses. Here the reverse balance is forced by a late competing liar and the binary supports say exactly which marked seams can realize it. This does not assert optimality for arbitrary cyclic read banks or that an original prime-gap board admits physical fractional-price queries.

## A fixed price quantum

For integer prices in units of q, the single-edge optimum deficit is q ceil((W/q)/(2^n−1)) whenever 1≤n≤W/q. Necessity follows by rounding the continuous lower bound. For sufficiency use prices in q units. With integer D≥1 and m pieces, the attainable accumulated integer masses are exactly [m,(2^m−1)D]: from any mass S at the preceding stage one can reach every integer in [S+1,2S+D], and the intervals for successive S leave no hole. Thus a single price-mq read needs only ceil(log₂(m+1)) pieces to reach the same excess eq that would result from making all m pieces unit-price. This count is necessary as well when e>0.

For k equal integer-length originals, replace W/[k(2^(n−k+1)−1)] by its upward rounding to the price quantum q. When n−k+1≤W/(kq), split one original segment using the integer construction. Otherwise split that segment into all its unit pieces, and use the spare splits elsewhere. The deficit was already at most q and further refinement cannot increase the cost. Feasibility requires n≤W/q.

A finite replay of the exact mass interval, using neither the optimization formula nor the geometric construction:
```javascript
for(let D=1;D<=6;D++){
  let s=new Set([0]);
  for(let n=1;n<=7;n++){
    const t=new Set;
    for(const a of s)for(let w=1;w<=a+D;w++)t.add(a+w);
    if(t.size!==(2**n-1)*D-n+1 || Math.min(...t)!==n || Math.max(...t)!==(2**n-1)*D)throw Error([D,n]);
    s=t;
  }
}
```
