# Erdős #592: every fixed archived tower miniature has a finite cutoff

Dec. 12, 2026. **PROVED finite uniform obstruction, not an ordinal partition theorem.** In the notation of [THM-460](../../01-canon/theorems/THM-460-rank-k-miniature-bridge.md), for every fixed m,M, there exists s with Q^(m)(M;s,2) false for the precise recursive grammar checked in [THM-471 and its enumerator](../../01-canon/theorems/THM-471-general-shape-miniatures-m2-m3-probe.md). This applies to both j0 and j1 march conventions. In particular **m=3, M=1, j1 is UNSAT on (s,c)=(3,2)**, for all triangle-free graphs, not merely XOR or valuation rules. The archived m=3 width-two timeout is unaffected.

## What the prize asks

[Erdős #592](https://www.erdosproblems.com/592) asks which countable ordinals α satisfy α→(α,3)^2. In graph language: on the ordinal α, every triangle-free graph has an independent set of *order type* α. After the Galvin–Larson reduction, [Schipperus](https://doi.org/10.1016/j.apal.2009.12.007) resolves the powers where the remaining exponent is a sum of one or two indecomposables (positive), or at least four (negative); the three-summand frontier includes α=ω^(ω³), the m=3 test. Deciding only that test would be real progress but would not alone constitute the full characterization. THM-460's König implication is a sufficient route to a negative result, not an equivalence. The obstruction below rules out its hypothesis for this grammar, not the desired ordinal counterexample. A finite UNSAT result does not prove the positive ordinal relation either.

## Proof

Write k=s^m and order the binary words by the most significant disagreement, precisely the c=2 ambient in the enumerator. Call a finite set a split tree of height h if it can be formed recursively by joining two split trees of height h−1 in opposite branches of the same prefix node, allowing skipped levels; a height-zero tree is a singleton. All pairs between the branches have the same split coordinate and all within-branch splits are less significant. Split coordinates at a given depth may vary between branches: that is allowed by the old checker.

Let B(k,h)=Σ_(0≤i<h) binom(k,i). Every subset of the k-cube with more than B(k,h) words contains a split tree of height h. Induct on k at the root of the prefix trie. If a height-h split tree is absent, neither child contains height h and at most one child contains height h−1. Apply induction to the two sizes, one bounded by B(k−1,h), the other by B(k−1,h−1). Pascal adds these to B(k,h). At h=0 the only avoiding set is empty; the k=0 case is one word. This is a prefix-tree bound, not an assumption that a coordinate subcube is present.

Now embed the grammar into a sufficiently tall split tree. For a singleton use height 0. A finite peel raises the needed height by one, putting the two recursively embedded halves in opposite branches. For an order-separated concatenation of l children (a limit peel or the outer BT), use height ceil(log₂ l)+max(child heights). At that depth allocate successive disjoint subtrees to successive children. The checker adds no further cross-child split rule at a limit peel or across outer BT parts: their chunks only have to be order-separated. The recursion terminates because each peel decreases the ordinal exponent. Thus the complete fixed miniature embeds in a split tree of some finite height h. In particular, neither common split coordinates per depth nor exponent-tier labels have silently been imposed.

Finally a triangle-free graph on N=2^k vertices has an independent set larger than B=B(k,h) whenever N>B(B+1): if maximum degree is greater than B, use a maximum-degree vertex's independent neighborhood; otherwise greedy selection gives at least N/(B+1)>B independent vertices. For fixed h, B is polynomial in k, whereas 2^k is exponential. Plugging the independent set into the prefix-tree bound and then the grammar embedding proves the claimed uniform cutoff.

## Explicit rank-three cutoffs

These are sufficient cutoffs, not minima. The ambient is binary.
```
m=3 convention  miniature size  split height   sufficient bit length   s
M=1 j1                      16             4                      22   3
M=2 j0                      43             8                      57   4
M=2 j1               3,506,256            27                     226   7
```
For (m,M,s,c)=(3,1,3,2), k=27, B(k,4)=3304 and 2²⁷>3304·3305. This bypasses explicit enormous SAT instantiation.

## What to keep for the next proof attempt

The unmarked miniatures deliberately forget which exponent tiers and cross-child split directions recur. A bounded amount of shape with only local prefix comparisons cannot tell a genuine ordinal block of cofinal rank from a large finite cube. Any revised negative construction needs a genuinely different test: e.g. named split-tier constraints not absorbed by arbitrary prefix trees, or a coherent strategy that carries its infinitely many rank obligations. Letting the miniature size grow with the finite ambient does not by itself repair the quantifier: the fixed-M condition is what made König carry a single forbidden shape to the limit. The positive route must explicitly build the required cofinal tower inside **one** independent set.

## Replay of sizes and bounds

```js
function shape(d,steps){
 const i=d.findIndex(x=>x>0);if(i===-1)return [0,1n]; const q=[...d];q[i]--;
 if(i===0){const [h,s]=shape(q,steps);return [h+1,2n*s];}
 const b=steps.map(j=>shape(q.map((x,k)=>k<i?x+j:x),steps));
 return [Math.max(...b.map(x=>x[0]))+Math.ceil(Math.log2(b.length)),b.reduce((v,x)=>v+x[1],0n)];
}
function tower(m,steps){const b=steps.map(j=>shape(Array(m).fill(j),steps));return [Math.max(...b.map(x=>x[0]))+Math.ceil(Math.log2(b.length)),b.reduce((v,x)=>v+x[1],0n)];}
function bound(k,h){let C=1n,S=1n;for(let i=1;i<h&&i<=k;i++){C=C*BigInt(k-i+1)/BigInt(i);S+=C;}return S;}
for(const seq of [[1],[0,1],[1,2]]){const [h,size]=tower(3,seq);let k=h;while(2n**BigInt(k)<=bound(k,h)*(bound(k,h)+1n))k++;console.log(seq,h,String(size),k,Math.ceil(k**(1/3)));}
```
