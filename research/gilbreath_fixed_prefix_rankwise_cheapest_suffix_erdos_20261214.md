# Cheapest continuation of a marked Gilbreath row prefix

**Proved for constant rows on integer tapes.** [Shannon's final-turn theorem](https://github.com/eliottcassidy2000/math/blob/9b4d77b7a1ecd8641b68d6778247e0b63cc7b3de/05-knowledge/results/shannon_gilbreath_rare_turn_exact_period_and_frequency_20261214.md) optimizes over mixed direction words. Here the prefix is fixed and can itself be mixed. The [integral endpoint atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/0fbfa82b7f8df9249bb465e55f3c0341256fbf39/abstract-concepts/gilbreath-endpoint-mask-integral-cones.md#exact-cost-and-generating-function) and [pointwise descent weights](https://github.com/eliottcassidy2000/math/blob/0a456b8e679f5b0e9e880a6470d107572e54f802/05-knowledge/results/shannon_gilbreath_sharp_one_spare_three_decks_20261214.md#eulers-inverse-coordinates-have-permutation-descent-weights) give the translation to gap costs.

Let n denote the number of positive gaps and k≤n−1 the number of prescribed strict constant winner rows. Any subsequent rows are ties. Fix a prefix of directions of length d≥1. The completion that repeats the last fixed direction through row k simultaneously minimizes **every gap at the same named positive row minima**, and therefore maximizes the number of realizations for **every** interval cutoff [1,P]. The leading coefficient is strictly greater than that of any other completion. The minimization is pointwise in source position, not just a span comparison.

## Sorted-tail injection

Write a length-j row prefix as an ascent/descent word on j+1 selected labels, using a descent for R. For j≥d compare the candidate with the fixed continuation. In a realizing permutation for the fixed continuation, keep the first d labels in place, and retain the set of the remaining labels. They are all strictly on the side of label d dictated by comparison d. Rearrange just those labels into a permutation with the desired internal comparisons d+1 through j. Use a canonical ordering: the lexicographically first linear extension of the directed path specifying those comparisons. The comparison at d still holds; the previous comparisons are unchanged. This is injective because sorting the tail in the original fixed direction recovers the original permutation. In particular this preserves the first label exactly, not just its rank.

For every depth j and every original source site i, the coefficient of the depth-j minimum at i counts such ordered selections whose first label is i. To see this directly, a backward summation skips the current label and chooses an earlier or later one according to the marked direction. Deleting the chosen labels one at a time converts the current summation position to a rank in the remaining ordered labels. Thus the sorted-tail injection reduces every coefficient simultaneously. Holding the same positive minima and translation, it maps each representation for a more expensive word to the representation for the fixed continuation with those parameters. This is an injection on realizations, not a pointwise map on prime tuples.

If a continuation changes direction again, look at the first such change. Assign the increasing part after the boundary strictly above the boundary label (reverse signs for a decreasing part), then put every label after the turn strictly below the boundary and in an order that satisfies the remaining interior path. Choose the prefix labels separately to satisfy their path order with the boundary label fixed. Ranking these distinct reals gives a valid permutation not in the image. Hence a strict weight inequality holds at some depth, and comparing the products of the gap-span weights gives strict inequality of the leading coefficients.

## Exact cost of a prescribed first turn

If the first switch occurs at row r, with 2≤r≤k, the best word is R^(r−1)L^(k−r+1) or its reflection. Write W_j=binom(n,j+1) times the descent count at depth j. The factor relative to a no-turn word is 1 for j<r and binom(j,r−1) for j≥r: put the extremal label at position r and choose the r−1 labels that precede it. Consequently the best leading coefficient at that exact first-switch depth divided by the no-switch coefficient is
```
product ( 1 / binom(j,r−1), for j=r,…,k ).
```
At k=4 the denominator is 24 for first switch at row 2, 18 at row 3, and 4 at row 4. A known late change can be inexpensive; earliest switch depth and total count of turns are different information. For unconstrained future directions the theorem uses only one named boundary comparison, akin to the [terminal polarity sidecar in the atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/prime-switch-games-terminal-polarity-and-copy-threshold.md), but there is no transfer of complexity classes.

**Limit.** This proof is for constant rows and identical integer minima parameters. For a marked residue chart the minima can be constrained differently on different words, so the injection does not ensure order on a common arithmetic fiber. It also does not assert realizability on consecutive primes.

## Exact replay (JavaScript)

```js
function des(n){const out={};function rec(p,used){
if(p.length===n){let w=p.slice(1).map((v,i)=>p[i]>v?'R':'L').join('');(out[w]??=Array(n).fill(0))[p[0]]++;return;}
for(let p0=0;p0<n;p0++)if(!used.has(p0)){used.add(p0);rec([...p,p0],used);used.delete(p0);}
}rec([],new Set());return out;}
let comparisons=0,strict=0;
for(let n=2;n<=8;n++){const a=des(n);for(const [w,data] of Object.entries(a))for(let d=1;d<=w.length;d++){const z=w.slice(0,d)+w[d-1].repeat(w.length-d), q=a[z];comparisons+=n;if(q.some((x,i)=>x>data[i]))throw Error(JSON.stringify({w,d,q,data}));if(w!==z){strict++;if(!q.some((x,i)=>x<data[i]))throw Error("missing strict inequality");}}}
console.log({comparisons,strict});
```

Observed: `{"comparisons":11260,"strict":1044}`.

## Prime-subsequence corollary

[Shannon's shared tie-lattice theorem](https://github.com/eliottcassidy2000/math/blob/ec370ef0da4720aa630a4e00ed324debe94c71c8/05-knowledge/results/shannon_gilbreath_rare_turn_exact_period_and_frequency_20261214.md#prime-subsequence-consequence-no-reversal-within-this-particular-family) supplies an additional conclusion. At fixed n and k all directions have the same integer Newton evaluation lattice of degree at most k+1. Therefore their prime linear forms and singular series are identical. The direction-dependent leading factor for increasing prime tuples (intervening primes allowed) is just the integer cone volume. The monotone continuation is consequently also asymptotically best on prime subsequences, and the exact first-turn product in this note gives the prime-subsequence ratio as well. This is an asymptotic volume transfer, not a claim that the sorted-tail injection itself sends primes to primes or that finite cutoffs preserve their order.
