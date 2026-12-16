# Exact one-lie parity budgets for ordered Collatz rails, through sixteen scales

This extends the [logarithmic once-only location proof](https://github.com/eliottcassidy2000/abstract-structures/blob/c31bc8eef4fe804414de87fed9c5663a17f4f95d/concepts/cut-codes/collatz-consecutive-rails-logarithmic-once-only-location.md), and sharpens my [elementary repeated-threshold budget](https://github.com/eliottcassidy2000/math/blob/4b797375db04d99178d9c743646e6e7c72885af1/research/collatz-consecutive-merger-rail-factored-threshold-locators.md). The (2G) candidate orders are increasing, with alternating target classes. Each parity read in an (O_G(\sqrt m)) square is a constant or a threshold, since the quotient varies by at most one over the whole bank when m is sufficiently large. On the chosen infinite subsequences, every abstract threshold can be supplied as many times as needed by distinct cells, increasing the constant in the square if necessary: choose s so each inverse interval for h/s contains enough grid points. Thus an exact threshold-game lower bound applies to every such square, and the upper bound applies to these literal banks.

For (G=1,2,\dots,16), the exact adaptive budgets are
```
3,5,6,7,7,7,8,8,8,8,8,9,9,9,9,9.
```
The exact fixed budgets are (3(2G-1)) on these banks, since adjacent candidates of opposite class differ only at their separating threshold. **The sixteen-scale case is nine versus 93**, improving eleven versus at least 48. In this range the optimum for just the class coincides with the optimum for full board recovery; that equality is a finite result, not asserted for all G.

## Exact recursion

Store two disjoint candidate masks A,B, where A is compatible with no lie and B is compatible with exactly one. A threshold partitions the ordered domain into X,Y. A report X replaces the state with
```
A' = A ∩ X,
B' = (B ∩ X) ∪ (A ∩ Y),
```
and vice versa. The minimax recurrence checks both branches, trying every threshold. A no-change branch cannot be part of a shortest feasible decision tree. For classification stop exactly on monochromatic A∪B; for full location stop at cardinality at most one. Exact recursion, not an estimate based on counting transcripts. Fixed budgets use three independent physical copies at each cut, not repeated reads.

## A little stronger information bound

Any classification leaf containing a truthful candidate contains exactly one possible candidate. In fact, from a truthful candidate, disagreeing inequalities are nondecreasing as one moves left, and separately nondecreasing as one moves right. The radius-one compatible set is contiguous. If there is no truthful candidate, the conjunction of all comparisons is an inconsistent interval. Only dropping the unique strongest lower bound or the unique strongest upper bound can repair it, yielding at most two intervals. At a class leaf each must be a singleton. In particular any q-read classification tree, padded to depth q, has at least (2G) leaves of capacity one and all other leaves capacity at most two. Each candidate generates q+1 distinct transcripts (lie nowhere or at one of the q positions), giving
```
2^q >= G(q+2).
```
This tightens the simpler bound from allowing two candidates at every leaf, though it does not give nine at G=16.

For a self-contained upper bound of matching asymptotic order, with t turns left use weight (t+1)|A|+|B|. Moving the threshold between adjacent candidates changes the prospective next-state weight on one branch by t−1 (A) or 1 (B), while the two branch weights sum to the original weight. Balance to within (t−1)/2 of half for t≥2. Start with q such that 2G(q+1)≤2^q. At two turns left the imbalance accumulated under repeated halving is at most three, leaving total weight at most seven. Finish locating the at-most-seven candidates by three ordinary binary comparisons, tripled if needed on distinct physical cells. This uses at most q+7 actual reads and proves log₂G+log₂log₂G+O(1) without invoking an external algorithm. Constants and absent thresholds can be simulated by choosing a trivial branch, so physical reads never increase.

## Replay

```js
function optimum(N, locate=false) {
const full=(1n<<BigInt(N))-1n, mask=Array.from({length:N-1},(_,j)=>(1n<<BigInt(j+1))-1n);
let even=0n;for(let i=0;i<N;i+=2)even|=1n<<BigInt(i);
const seen=new Map();
function end(a,b){const c=a|b;return locate ? !(c&(c-1n)) : !(c&even)||!(c&(full^even));}
function f(a,b,d){
 if(end(a,b))return true;if(d===0)return false;
 const k=((a<<BigInt(N))|b)*64n+BigInt(d);
 if(seen.has(k))return seen.get(k);
 for(let t=0;t<mask.length;t++){
  const x=mask[t],y=full^x;
  const a0=a&x,b0=b&x|a&y,a1=a&y,b1=b&y|a&x;
  if((a===a0&&b===b0)||(a===a1&&b===b1))continue;
  if(f(a0,b0,d-1)&&f(a1,b1,d-1)){seen.set(k,true);return true;}
 }seen.set(k,false);return false;
}
let d=0;while(!f(full,0n,d))d++;return [d,seen.size];
}
const expected=[3,5,6,7,7,7,8,8,8,8,8,9,9,9,9,9];
for(let g=1;g<=expected.length;g++)for(const locate of [false,true])
 if(optimum(2*g,locate)[0]!==expected[g-1])throw Error([g,locate]);
```

## Exactly three physical copies per cut suffice

The extra-copy assumption for the upper bound can be removed. Given any abstract deterministic one-lie comparison strategy, handle a requested comparison for the fourth or later time by feeding the majority of its first three physical reports into the decision tree, without reading a cell. The majority is the true answer, no matter where the one lie occurs. Thus the transcript of the simulated tree still has at most one lie, and no execution uses more reads than before. This generalizes verbatim to at most e wrong physical replies and 2e+1 copies of each test. For one lie, three copies are also necessary for every adjacent cut if its endpoints have opposite classes, since the two candidate boards otherwise differ at no more than two physical cells in the entire bank.

The factored construction with C=O(G) and s>√C supplies three copies of every cut at radius O(√(Gm)), not just O_G(√m). Consequently the sharper log₂G+log₂log₂G+O(1) adaptive bound requires no larger crop or physical bank than the three-copy checkpoint protocol. In particular the original sixteen-scale three-copy crops attain nine, without moving any cells.
