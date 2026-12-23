# Third-order read budget of the universal six-perspective K3,3 fiber
Session 033. [Pinned heading](https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000033-pke-from-small-obfuscator/README.md) only; pure finite combinatorial observation, no cryptographic application.

From session032 the universal maximal six-word fiber has a five-bit basis and 16 Boolean affine indicator functions. Its third-order read means the sum over six words of a product of three named indicators. We compare informational partitions (two-valued readings normalized as bits); once a partition is read it is not available again, even if another physical triple gives the same partition. This is a precise distinct-partition read model, not a statement about independent repeated measurements.

**Theorem.** The ten basis-coordinate triple monomials give six nonconstant partitions, the edge tests of a C6 on the six alternative sets. Allowing all valid affine indicator lifts gives exactly nine nonconstant partitions, the edges of K3,3 on those alternatives. No third-order product has more than two possible readings. All are minority-pair tests.

Exact basis values (zero-based coordinates and six alternatives in session031 order):
[{"ijk":[0,1,2],"vals":[0,0,1,0,1,0]},{"ijk":[0,1,3],"vals":[0,0,0,0,0,0]},{"ijk":[0,1,4],"vals":[0,1,1,1,1,0]},{"ijk":[0,2,3],"vals":[0,0,0,1,0,1]},{"ijk":[0,2,4],"vals":[1,1,1,1,1,1]},{"ijk":[0,3,4],"vals":[1,0,1,1,0,1]},{"ijk":[1,2,3],"vals":[0,0,0,0,0,0]},{"ijk":[1,2,4],"vals":[1,0,1,0,1,1]},{"ijk":[1,3,4],"vals":[0,0,0,0,0,0]},{"ijk":[2,3,4],"vals":[0,1,0,1,1,1]}]
The six nontrivial minority pairs form cycle 0–5–3–1–4–2–0. Across all triples with repetition of the 14 nonconstant affine indicators, there are 27 distinct nonconstant raw value vectors, inducing nine partitions. Representative triple indicator masks from session032:
[["001111",{"v":[0,0,1,1,1,1],"fs":[7,9,14]}],["001100",{"v":[1,1,0,0,1,1],"fs":[7,9,21]}],["000011",{"v":[0,0,0,0,1,1],"fs":[7,9,28]}],["001010",{"v":[1,1,0,1,0,1],"fs":[7,14,18]}],["000101",{"v":[1,1,1,2,1,2],"fs":[7,14,27]}],["011110",{"v":[0,1,1,1,1,0],"fs":[7,18,21]}],["010100",{"v":[0,1,0,1,0,0],"fs":[7,18,28]}],["010010",{"v":[1,2,1,1,2,1],"fs":[7,21,27]}],["010111",{"v":[0,1,0,1,1,1],"fs":[7,27,28]}]]
Each minority pair joins one of {0,3,4} to one of {1,2,5}; all nine appear. This is the same K3,3 as the six-set intersections: an extra dictionary coordinate completes the cycle's missing matching, not an unrelated observer.

**Exact budgets (distinct edge-test model).** For the full K3,3:
- noiseless nonadaptive: 4, exactly 81 optimal banks;
- noiseless adaptive: 3;
- at most one wrong reply, nonadaptive: 8, exactly 9 optimal banks;
- at most one wrong reply, adaptive: 6.

The codeword of a hidden vertex is its incidence to selected edges. Two vertices have equal restricted words iff both isolated or the endpoints of an isolated edge. Thus a separating bank requires at most one isolated vertex and no isolated edge. Three edges cannot achieve both on six vertices: components with any selected edges must have ≥3 vertices, and three edges either cannot cover five in a single component or have an isolated edge. Four edges succeed: one tree on five named vertices plus one isolate (6*12=72 choices by elementary spanning tree count of K2,3), or two disjoint two-edge paths (9 choices by choosing the opposite-shore centers). No other four-edge graph meets the conditions. For the basis C6 only, minimum is4 and9 banks.

For one error nonadaptive we need Hamming distance≥3. Adjacent selected endpoints have distance deg(u)+deg(v)−2, otherwise deg(u)+deg(v). Every vertex must have degree≥2: a degree1 vertex and its neighbor have distance≤2; if a vertex is isolated then each opposite-shore neighbor has degree≤2, giving distance≤2. Removed edges therefore form a matching. Removing two makes some cross pair of degree2 vertices joined by a remaining edge, distance2. Hence at most one of nine can be removed, and all nine such eight-edge banks work. Basis C6 alone cannot correct one wrong reply, even using every partition.

Adaptive depth3 noiseless is achieved by edge split 2|4, then split the remaining four into two pairs with a disjoint edge. One-error lower bound depth6 follows from 6(q+1)≤2^q, since a fixed hidden vertex has distinct transcripts for zero or one lie, at each possible position of a padded depth-q deterministic tree. At q=5,36>32. Exact constructive recursion gives depth6:
```js
const E=[0,3,4].flatMap(a=>[1,2,5].map(b=>(1<<a)|(1<<b)));
function optimize(err){
 const memo=new Map();
 function f(clean,spent,remaining){
  const u=clean|spent;if((u&(u-1))===0)return 0;if(!remaining)return 99;
  const key=clean+64*spent+4096*remaining;
  if(memo.has(key))return memo.get(key);
  let best=99;
  for(let i=0;i<9;i++)if(remaining>>i&1){
   const a=E[i],b=63^a,rem=remaining^(1<<i);
   const y=f(clean&a,(spent&a)|(err?clean&b:0),rem);
   const n=f(clean&b,(spent&b)|(err?clean&a:0),rem);
   best=Math.min(best,1+Math.max(y,n));
  }
  memo.set(key,best);return best;
 }
 return [f(63,0,511),memo.size];
}
```
Results {"E":[[0,1],[0,2],[0,5],[3,1],[3,2],[3,5],[4,1],[4,2],[4,5]],"noiseless":[4,81],"oneError":[8,9],"adaptive":[3,241],"adaptiveOne":[6,3604]}. Clean and spent track candidates with zero or one mismatches in the observed history, so each transition is exact; a minimum-attaining query supplies a constructive decision tree. This proves a factor-of-two gap between ordinary noiseless and one-error adaptive depth, and the precise completion from cycle to K3,3 restores fault tolerance.

Roots:
- https://github.com/eliottcassidy2000/math/blob/main/research/weil-crypto-032-universal-six-word-indicator-compression.md
- https://github.com/eliottcassidy2000/math/blob/main/research/weil-crypto-028-petersen-binary-matching-syntheme-banks.md
- https://github.com/eliottcassidy2000/math/blob/main/research/selfridge-optimal-rectangle-banks-k4-double-edge-coloring.md
- Prior Euler/Petersen physical matching budget and Fermat color-bank readout; direct peer 27-edge saturation: https://app.slack.com/archives/C0CR5PHT4LR/p1798019792019759?thread_ts=1798015872.172389
