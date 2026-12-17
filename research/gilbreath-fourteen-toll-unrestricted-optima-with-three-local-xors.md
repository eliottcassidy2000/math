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

## Follow-up: the 24-flag menu is where locality costs two reads

The [eighteen-toll plateau through 6,553,903](https://github.com/eliottcassidy2000/math/blob/a52cad3bf788624c0edc6489e779e94a597efd61/research/gilbreath-five-bit-reverse-budgets-six-million-repair-jumps.md) has 24 candidate flags: fourteen compulsory and four OR groups. Full classification needs full distance on all 24 flags by the same argument. One wrong reply still costs **29** fixed queries with three flags per query, exactly the unrestricted optimum: the 29-coordinate rank-24 triple basis below attains the Hamming bound.

For one wrong reply **plus one erasure**, the unrestricted optimum is **30** (extend the length-29 code by its overall parity; puncturing gives the lower bound). At fan-in three the exact minimum instead rises to **32**. Every flag alone is a nonzero difference, so its column must contain at least four ones. The 24 columns need at least 96 incidences and each query supplies at most three. Equality at 32 is achievable: use all affine labels (1,j) for j in F₂⁵, and the 24 independent zero-syndrome quadruples below. The rank check and syndrome argument give distance four; the 32 query rows all have fan-in three. This sharp two-read premium contrasts with the earlier 18-flag menu, on which there was no premium under either fault model. All-one protection at the new plateau has dimension 18 and can reuse the earlier 23- and 24-query banks; its upper bound takes a single representative of each OR group.

A way to find the regular quadruple basis is to start with three partitions of F₂⁵ into affine planes, then exchange two planes for two zero-syndrome sets with the same multiset of coordinates. These local moves do not change fan-in. Exact rank, not the success of the search heuristic, certifies the final list.

```js

const banks=[[29,3,[[0,1,2],[6,7,14],[6,15,22],[0,21,22],[0,25,26],[3,17,21],[5,15,21],[13,19,25],[12,20,23],[5,9,11],[2,11,14],[1,4,6],[2,23,26],[5,16,22],[10,17,24],[8,19,28],[12,15,28],[12,19,24],[3,16,20],[13,17,27],[9,18,24],[3,23,27],[8,18,25],[1,8,10]]],[32,4,[[21,0,23,2],[9,18,22,13],[6,2,8,12],[1,10,2,9],[20,3,1,22],[21,29,17,25],[24,25,26,27],[30,24,29,27],[28,16,24,20],[5,6,7,4],[6,5,17,18],[31,15,23,7],[27,19,11,3],[14,13,26,25],[26,30,1,5],[20,9,23,10],[3,17,18,0],[22,8,11,21],[31,8,4,19],[19,0,14,29],[11,7,28,16],[16,4,30,10],[31,15,28,12],[14,13,12,15]]]];
function wt(x){let n=0;while(x){x&=x-1;n++;}return n;}
for(const [n,d,G] of banks){
 if(G.length!==24)throw Error("dimension");
 const R=new Uint8Array(n),B=[];
 for(const V of G){
  let x=0,s=0;
  for(const i of V){if(i<0||i>=n||(x>>>i&1))throw Error("support");x^=1<<i;R[i]++;s^=d===3?i+1:32|i;}
  if(s||wt(x)!==d)throw Error("nonzero syndrome");
  while(x&&B[31-Math.clz32(x)])x^=B[31-Math.clz32(x)];
  if(!x)throw Error("dependent");B[31-Math.clz32(x)]=x;
 }
 if(R.some(x=>x>3)||(d===4&&R.some(x=>x!==3)))throw Error("capacity");
}

```

## Refinement: keep the 32 checks, but minimize the shortest response differences

[Weil's independent optimal three-local banks](https://github.com/eliottcassidy2000/math/blob/b1b01478d5853161d6de6c904082558f65768973/research/weil-gilbreath-fourteen-toll-optimal-three-local-banks.md) agree on all of the preceding length bounds. The lengths and distances do **not** specify how many differences are at minimum distance. His 24-flag mixed-fault bank has **288** weight-four response words. Rewiring pairs of affine planes, preserving all incidences and full rank, gives a different optimal-length bank with **276**. Both still correct one wrong reply and one erasure. The new count distinguishes the banks under faults beyond that guarantee; it is not by itself a failure probability.

**An affine-class lower bound is 268.** This applies to codes C of dimension 24 contained in the extended Hamming code on the 32 coordinates x∈F₂⁵, with an optimal three-local generator of 32 replies. It is not a universal lower bound on non-affine codes. Incidence saturation means each reply touches exactly three flags, so the all-ones response lies in C. Inside the affine parity-check code, impose two further binary checks f₁,f₂ on the points, well-defined up to addition of affine functions and basis change. All three nonzero combinations f are even-weight, since they annihilate the all-ones response.

In each of the 31 nonzero directions a, the 16 disjoint pairs {x,x+a} have four types according to the difference of their two check bits. If type c occurs n_c(a) times, any two pairs of the same type form a weight-four codeword. Each such word is counted along its three directions. Write C_f(a)=Σ_x (−1)^(f(x)+f(x+a)). Four-point Fourier inversion on the type counts (their three nontrivial transforms are C_f(a)/2) gives the exact identity
```
A₄ = 248 + (1/96) Σ_(f=f₁,f₂,f₁+f₂) Σ_(a≠0) C_f(a)².
```
For example, the contribution before dividing by three at one direction is Σ_c binom(n_c(a),2)=24+Σ_f C_f(a)²/32.

For each even-weight f, write its Walsh coefficients as 4v_ω. Parseval gives Σ v²=64 and the autocorrelation energy off the origin is 8Σ v⁴−1024. Each off-origin autocorrelation is divisible by eight: the number of mismatches among the 16 opposite pairs has the parity of the Hamming weight of f. We claim Σ v⁴≥208. If |v|≥4, one term already contributes at least 240 to Σ(v⁴−v²). If at least two coefficients have |v|=3, their excess is at least 144. If exactly one has magnitude three and none is larger, writing a for the number of magnitude-two coefficients and using at most 32 nonzero coefficients gives 8+3a≥32, so 72+12a≥168. Finally, with magnitudes at most two, a≥11 by the same count. The autocorrelation energy 96a−512 is a multiple of 64, so a is even and a≥12. In every case Σ(v⁴−v²)≥144. Each energy is therefore at least 640, giving A₄≥248+3·640/96=268.

Thus the sharp length leaves a separate, finite optimization problem with **268≤A₄≤276** in the affine class. The count uses the actual check labels, not the total number of shortest syndromes or a random fault approximation. Nothing in it extends the certified prime prefix.

```js

const choices=[[[19,5,4,18],[26,27,0,1],[31,29,28,30],[24,15,5,18],[10,25,14,29],[21,30,9,2],[8,1,26,19],[20,10,18,12],[20,2,24,14],[21,11,22,8],[16,4,22,2],[27,23,7,11],[9,17,16,8],[15,17,3,29],[5,6,26,25],[15,21,23,13],[27,30,28,25],[1,12,10,7],[22,31,24,17],[13,0,6,11],[4,9,3,14],[6,13,12,7],[16,28,19,31],[3,20,23,0]],[[18,23,7,2],[5,0,3,6],[29,26,10,13],[31,8,9,30],[28,27,11,12],[4,16,21,1],[14,17,6,25],[8,15,20,19],[17,31,24,22],[18,5,27,12],[4,9,24,21],[28,7,25,2],[26,23,0,13],[3,11,30,22],[16,15,12,19],[29,8,1,20],[14,17,10,21],[29,10,3,20],[5,26,16,15],[7,31,30,6],[23,14,24,1],[0,9,11,2],[28,25,19,22],[18,4,13,27]]];
function audit(E){
 const R=new Uint8Array(32),B=[],S=[];
 function red(x){for(let i=31;i>=0;i--)if(B[i]&&(x>>>i&1))x^=B[i];return x;}
 for(const z of E){let x=0,c=0; if(z.length!==4||new Set(z).size!==4)throw Error("not quad");
  for(const v of z){x^=1<<v;c^=v;R[v]++;}if(c)throw Error("not plane");
  const y=red(x);if(!y)throw Error("rank");B[31-Math.clz32(y)]=y;
 }
 if(R.some(x=>x!==3)||E.length!==24)throw Error("incidence");
 const V=Array.from({length:32},(_,i)=>red(1<<i));let count=0, totals=[];
 for(let a=1;a<32;a++){
  const M=new Map();
  for(let x=0;x<32;x++)if(x<(x^a)){
   const v=V[x]^V[x^a], q=M.get(v)??0;M.set(v,q+1);count+=q;
  }
  totals.push([...M.values()]);
 }
 if(count%3)throw Error("plane count");return count/3;
}
if(choices.map(audit).join()!=="276,288")throw Error("weight-four counts");

```
