# Three-local XORs attain the unrestricted noisy budget of the fourteen-toll bank

At the [fixed prime prefix through 6,538,487](https://github.com/eliottcassidy2000/math/blob/6b6dc7b90cf2a4f28fef2a8e7e82c203d7b74e3c/research/littlewood-gilbreath-toll-repair-coalescence-and-six-million-minimum-banks.md), the valid repair formula has eleven compulsory flags and three choice groups of sizes 2,3,2. [Unrestricted and pairwise XOR budgets](https://github.com/eliottcassidy2000/math/blob/cdbc691f1bc664379bbfe9f7a2cca0f1d4d87301/research/gilbreath-fourteen-toll-noisy-readout-three-choice-blocks.md) are known for one wrong reply. Allow just one more flag per query. The optimal **arbitrary-XOR** counts are already attained, for one wrong reply alone **and** for one wrong reply plus one erased reply:

| Fixed queries | Protect actual all-one certificate | Classify all valid and invalid repairs |
|---|---:|---:|
| One wrong, arbitrary XORs or at most three flags | **19** | **23** |
| One wrong and one erasure, arbitrary XORs or at most three flags | **20** | **24** |

These are affirmative non-systematic constructions: no direct-read requirement. The last row's full classifier has a particularly rigid incidence pattern: all 24 queries touch exactly three flags, and each of its 18 named flags enters exactly four queries. This is a finite noisy-readout result. It does not protect the original low-bit tape or compute the deep path tolls.

## Why the correct dimensions are 14 and 18

For all-one protection, restrict any query system to the difference subspace where a choice block is either unchanged or flipped in its entirety. Every nonzero difference in that 14-dimensional space takes the all-one vector to an invalid repair. Thus its image must have the full minimum distance (three or four). Conversely, protecting the eleven compulsory flags and just one selected flag from each choice group suffices for all-one certification; valid inputs where only a different alternative is present need not be accepted.

For full classification all 18 flags matter: if a nonzero difference touches a compulsory flag, it crosses good to bad on any good input. Otherwise choose the good input to agree with the difference on one touched choice block, and choose any nonzero assignments on the rest. The difference then zeroes that whole block. Consequently every nonzero difference must give response distance three or four. Splitting a distance ≤2 difference over two error patterns, and erasing one differing bit at distance 3 for the stronger fault model, proves necessity. Unique decoding proves sufficiency.

With k=14 or 18, the disjoint-radius-one-ball bound gives length at least 19 or 23, respectively (2^k(1+n)≤2^n). Puncturing any distance-four code gives distance at least three with one fewer coordinate, so length at least 20 or 24 in the stronger model.

## Build a basis of short dependency words, not a systematic generator

For distance three assign the n physical reply coordinates the nonzero distinct parity-check labels 1,…,n in F₂⁵. For distance four use labels (1,j) in F₂×F₂⁵ for j=0,…,n−1, so every odd-size sum is nonzero. In the first case the kernel has distance at least three; in the second, at least four since no two labels agree.

The rows printed below are supports of **columns of the query matrix**: each column is a triple of labels summing to zero, or a quadruple of affine labels summing to zero. Choose independent such columns with at most three columns passing through any reply coordinate. Reading the incidence list in the other direction gives the physical XOR queries, each involving at most three flags. The explicit choices have dimensions 14 and 18, attain the lower-bound lengths, and their response distances equal three and four. For full classification with one error and one erasure, the needed 18 columns force at least 72 incidences (each must have weight ≥4) and the 24 queries permit at most 72; hence the two regularities asserted above.

The difference from [systematic three-local readout](https://github.com/eliottcassidy2000/math/blob/805e23d8760ae0f9e916b9b79b941ae34102bf4b/research/gilbreath-systematic-error-erasure-incidence-sharp-regimes.md) is placement, not noise tolerance. Keeping all input coordinates as direct reads forces a separate incidence budget for each of their extra copies. Here few coordinates are reserved in advance; sparse parity *dependencies* directly supply a basis. The construction proves these four lengths, not that every shortened Hamming or extended Hamming code admits a three-local generator at arbitrary dimensions.

### Archive transfers

- [December reversible Platonic reports](https://github.com/eliottcassidy2000/math/blob/36a1b47ed0e9e9d3668ca9c5eeedf987b7ab0290/05-knowledge/results/nim39_fraction_dynamics_20261210/DECIMAL-MERGES.md) distinguish observable side from internal interactions; here the transpose of the chosen incidence basis is the actual query bank. The Platonic graph ranks alone do not construct it.
- [March graph depth-width audit](https://github.com/eliottcassidy2000/math/blob/e1add4cd7a9fda6f854e340c7e58fb2af3ef357e/04-computation/depth_width_general_s90al.py) keeps local width distinct from a global count. In this design fit each reply's fan-in before using the usual distance bound; a rank proof does not imply a sparse basis.
- [Named binary-run charges](https://github.com/eliottcassidy2000/math/blob/61e56a5098005c5d17f7c71ff3d20f20e3cc52ff/05-knowledge/results/nim39_fraction_dynamics_20261210/NIM-TURN-MISMATCH.md) require retaining where a path pays. That remains separate from error-correcting the readouts of the particular finite repairs.
- The [exact versus noisy atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/exact-vs-noisy-traces/README.md) motivates testing the fault model at the observed reply, not editing the raw prime gap.

### Exact replay

Uses zero-based reply coordinates, verifies every column label equation, and tests all nonzero flag differences by Gray-code traversal.
```js

const banks=[[19,3,[[0,1,2],[1,16,18],[3,7,11],[4,8,11],[0,13,14],[1,3,5],[0,5,6],[6,9,12],[2,15,18],[5,8,14],[4,7,12],[2,16,17],[6,10,11],[4,9,14]]],[23,3,[[0,21,22],[0,5,6],[0,17,18],[4,18,21],[1,12,14],[2,8,9],[6,10,11],[5,17,19],[5,18,20],[3,10,14],[1,11,13],[2,7,10],[4,8,11],[6,16,21],[4,7,12],[2,16,17],[3,16,20],[3,15,19]]],[20,4,[[12,14,16,18],[9,10,13,14],[4,5,8,9],[3,6,9,12],[8,10,16,18],[4,7,17,18],[0,2,17,19],[0,2,13,15],[3,7,10,14],[5,6,16,19],[3,4,11,12],[1,2,8,11],[1,5,11,15],[0,1,6,7]]],[24,4,[[2,5,16,23],[0,7,10,13],[12,14,17,19],[4,6,9,11],[2,5,8,15],[14,15,20,21],[1,7,8,14],[8,10,20,22],[9,11,13,15],[0,6,18,20],[3,5,16,22],[0,1,12,13],[17,19,21,23],[4,7,9,10],[2,3,16,17],[11,12,18,21],[1,4,19,22],[3,6,18,23]]]];
function wt(x){let n=0;while(x){x&=x-1;n++;}return n;}
for(const [n,d,G] of banks){
 const q=Array(n).fill(0), k=G.length, cols=[];
 for(let m=0;m<k;m++){
  let v=0,s=0;
  for(const j of G[m]){ if(j<0||j>=n|| (v>>j&1))throw Error("bad support");
    q[j]|=1<<m;v|=1<<j;s^=d===3?j+1:32|j;}
  if(s||wt(v)!==d)throw Error("bad syndrome");
  cols.push(v);
 }
 if(q.some(x=>wt(x)>3))throw Error("fan-in");
 let w=0, prev=0,min=n;
 for(let i=1;i<1<<k;i++){
  const gray=i^(i>>1);w^=cols[31-Math.clz32(gray^prev)];prev=gray;min=Math.min(min,wt(w));
 }
 if(min!==d)throw Error([n,d,min]);
}

```
