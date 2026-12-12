# The doubly regular fan decoder is better protected near flat words

For a fixed doubly regular reference A of order n let X=I+A. The [tight-frame four-port bank](https://github.com/eliottcassidy2000/math/blob/e1c3428064eb9a7626ed98b870ca72a5d50f2814/05-knowledge/results/hadamard_doubly_regular_tight_frame_four_port_decoder_20261212.md) measures the upper triangle of B(S)=XSXᵀ. Its ordinary regular tournament code has actual distance-three pairs by the [probe-triangle construction](https://github.com/eliottcassidy2000/math/commit/885c8fef61e60073a55506081b13ab62577422b6). For a doubly regular source, the [spectral clipping bound](https://github.com/eliottcassidy2000/math/commit/d6c75189b13b1854de8441459efe3af37319d752) gives a growing noise budget. Flat words in that restricted code have **linear local distance**, not merely the general square-root guarantee. At order seven, an exhaustive check gives exact doubly regular minimum distance six.

## A distance certificate from the energy of the changed probes

Let S,S' be distinct doubly regular sources, B=B(S), B'=B(S'), M=B'−B. Let F be the set of changed unordered reads, d=|F|, and use the Euclidean norm over unordered reads below. Set P=I−J/n. Tightness on the centered space gives XᵀX=(n+1)P+J/n, so both skew words have the same total squared energy: BᵀB=(n+1)² nP, and likewise for B'. Consequently
```
||M||² = −2 Σ_(ij∈F) B_ij M_ij,
||M|| ≤ 2 (Σ_(ij∈F) B_ij²)^(1/2).
```
In the tight-frame inverse (S'−S)=XᵀMX/(n+1)², each unordered-read coefficient in the numerator is the determinant of a 2×2 sign matrix, of magnitude at most two. A changed source arc has magnitude two. Therefore
```
(n+1)² ≤ Σ_(ij∈F) |M_ij|
        ≤ 2 sqrt(d Σ_(ij∈F) B_ij²).
```
Thus a local certificate at a word is obtained by sorting its read squares: if the sum of the largest d squares is below (n+1)^4/(4d), no other doubly regular word can differ in d or fewer reads. It is valid with either word as center. In particular, writing μ(B)=||B||_∞/(n+1) gives d≥ceil((n+1)/(2μ(B))). If S commutes with the reference A, then B=(n+1)S, so μ=1 and every other doubly regular board is at distance at least (n+1)/2. The reference itself is such a source. This is a guarantee for a word of known flatness, not a global linear lower bound for arbitrary doubly regular pairs.

A companion size comparison follows from ||M||²=4(n+1)² k, where k is the number of changed source arcs (the full Frobenius norms scale by (n+1)² and then both sides are halved). The same energy bound gives k≤Σ_F B_ij²/(n+1)². In particular k≤d at a commuting source. This says why a probe triangle representing a much larger arc reversal can exist in the regular tournament bank but cannot furnish a near collision around a flat doubly regular word.

## Exact order-seven calibration

Take the Paley reference on residues 0 through 6, with squares 1,2,4. Among all 2^21 tournaments, exactly 240 have outdegree 3 and one common out-neighbor per pair. Transformed through this reference, the 28,680 unordered pairs have the following histogram (distance: multiplicity):
```
6:784  7:1008  9:1288  10:1344  11:1512  12:1344  13:168
14:2016  15:4256  16:5880  17:5544  18:2800  19:672  21:64
```
Distance six is witnessed by arc masks 85298 and 159059, when bit i marks the i-th lexicographic unordered pair oriented forward. The reference also has 14 neighbors at distance six, its nearest. Thus the exact bank on doubly regular seven-boards corrects any two corrupted reads, and does so with one erasure as well (2e+s<6). Three adversarial corruptions already defeat uniform unique decoding. The computation is for labeled boards and this fixed frame.

### Replay (JavaScript)
```js
const n=7, e=[];
for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)e.push([i,j]);
const sq=new Set([1,2,4]);
const X=Array.from({length:n},(_,i)=>Array.from({length:n},(_,j)=>
  i===j||sq.has((j-i+n)%n)?1:-1));
const out=Array(n).fill(0), words=[], masks=[];
const pc=v=>{let c=0;for(;v;v&=v-1)c++;return c;};
for(let mask=0;mask<(1<<e.length);mask++){
  out.fill(0);
  for(let a=0;a<e.length;a++){
    const [i,j]=e[a]; if(mask>>a&1)out[i]|=1<<j;else out[j]|=1<<i;
  }
  if(!out.every(v=>pc(v)===3)||!e.every(([i,j])=>pc(out[i]&out[j])===1))continue;
  words.push(e.map(([i,j])=>e.reduce((s,[a,b])=>s+(out[a]>>b&1?1:-1)*
    (X[i][a]*X[j][b]-X[i][b]*X[j][a]),0)));
  masks.push(mask);
}
const h={}, radial={};
const ref=words.findIndex(w=>w.every((v,a)=>v===8*X[e[a][0]][e[a][1]]));
for(let i=0;i<words.length;i++)for(let j=i+1;j<words.length;j++){
  const d=words[i].reduce((s,z,k)=>s+(z!==words[j][k]),0);
  h[d]=(h[d]??0)+1;
  if(i===ref||j===ref)radial[d]=(radial[d]??0)+1;
}
const witA=words[masks.indexOf(85298)], witB=words[masks.indexOf(159059)];
if(words.length!==240||Math.min(...Object.keys(h).map(Number))!==6||
   h[6]!==784||radial[6]!==14||witA.reduce((s,z,k)=>s+(z!==witB[k]),0)!==6)
  throw Error("distance");
```
