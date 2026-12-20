# The two sixty-word elliptic sectors are the same signed interval code

The [level-11 distance law](elliptic-level11-optimal-orientation-pair-distance.md) uses P for length 9,10,11 cyclic intervals on twenty sites, and Q for the 60 optimum words in the nonzero-C31-midpoint, pure-C5-difference sector. Its two polynomials agree **in every coefficient**, not just in their first two moments: there is a signed coordinate permutation between the word sets. This also gives a sharp read budget that the distance spectrum alone would not imply.

Use the coordinate convention and signed-cycle certificate in the [degeneracy note](elliptic-level11-weighted-optimal-orientation-degeneracy.md). Given Q word w, at output j read input c[j] and xor g[j], where

    c = 0,3,4,7,8,1,2,5,6,9,10,13,14,17,18,11,12,15,16,19
    g = (0,1,1,0,0,1,1,0,0,1), then its bitwise complement.

The transformed words are exactly all sixty cyclic intervals of lengths 9,10,11. This preserves every labeled-word Hamming distance after the coordinate transport and commutes with simultaneous complement. It identifies the one-bit local-move graph as well, irrespective of the arcs' original labels. It does not identify the actual midpoint and difference roles.

## Exact reads

One query reads one named physical arc, thus one orientation bit in a sector (all the other arcs in the same signed orbit give that same bit after the known sign correction). Fixed means choose all queried arcs before seeing their orientations. Adaptive allows arbitrary further choices based on the answers. Count labeled orientations, not modulo reversal, for the full-budget statement.

* Either sixty-word sector needs all 20 fixed bits: every site can be the sole difference between a length-nine interval and an extending length-ten interval. Seven adaptive reads are sufficient and necessary; six do not work even though 2^6>60. The exact recursion below verifies the decision depth and applies to Q by the isometry.
* For one sector with reversal identified and a prescribed site normalized to zero, the other 19 sites are necessary for a fixed bank. Each can be the changed endpoint of a length-nine/ten pair avoiding site zero by choosing the arc to extend from the other side if necessary, or by complementing a pair that already contains zero. Six adaptive reads are exactly necessary: the original first read can be site zero by translation, and its two branches are equivalent by complement.
* For the whole product of labeled optimum orientations, the fixed/adaptive budgets by required translations are G: **27/14**, C31: **51/38**, C5: **77/51**, trivial: **178/152**. The independent free-bit counts are 7,31,37,138 respectively (read the Bernoulli factors of the distance law), and the structured sector counts are 1,1,2,2. Add the individual budgets. For the adaptive lower bound, an adversary in each factor can always select an answer that drops that factor's remaining optimal decision depth by at most one; a different factor's state is not changed by this query.

## One false physical read: fixed banks, no rereads

For G, C31, and C5 the exact one-error fixed budgets are respectively **81, 153, 231 distinct physical arcs**. Every coordinate has two optima differing only in that coordinate, so its orbit must supply at least three queried arcs: otherwise the two possible answer strings have intersecting radius-one Hamming balls. Conversely three physical reads per coordinate and per-coordinate majority suffice. Each bit orbit contains at least |H|≥5 arcs at these three symmetry levels, so this is possible without rereading any arc. In the unrestricted orientation there are two free coordinates of physical weight one. Two optima differing only on one such arc cannot be distinguished in the presence of one false answer, **even adaptively and even if all physical arcs are read**. This is a distinction between a bit in the code and the physical size of its orbit; the noiseless two-code isometry does not restore those lost copies.

## Exact replay (Node.js)

```js
const P = new Set();
for (let len=9;len<=11;len++) for (let st=0;st<20;st++) {
  let w=0;
  for(let j=0;j<len;j++) w|=1<<((st+j)%20);
  P.add(w);
}
const edges=[1,3].map((d,k)=>Array.from({length:20},(_,i)=>{
  const a=i%2,b=i>>1;
  return [2*((b+(k?1:4))%10)+(a+d)%2,((a+d)>>1)&1];
}));
const cycles=[],seen=new Set();
for(let i=0;i<20;i++) if(!seen.has(i)) {
  let v=[],j=i;
  while(!seen.has(j)){seen.add(j);v.push(j);j=edges[0][j][0]}
  cycles.push(v);
}
const assignments=cyc=>cyc.flatMap((_,defect)=>[0,1].map(first=>{
  let w=0,x=first;
  cyc.forEach((i,j)=>{w|=x<<i;x^=edges[0][i][1]^(j===defect?1:0)});
  return w;
}));
const c=[0,3,4,7,8,1,2,5,6,9,10,13,14,17,18,11,12,15,16,19];
const g=[0,1,1,0,0,1,1,0,0,1];
const image=new Set();
for(const a of assignments(cycles[0])) for(const b of assignments(cycles[1])) {
  const w=a|b;
  const loss=edges[1].reduce((t,[j,s],i)=>t+(((w>>i)^(w>>j)^s)&1),0);
  if(loss===2) image.add(c.reduce((t,i,j)=>t|((((w>>i)&1)^g[j%10]^(j>=10?1:0))<<j),0));
}
if(image.size!==60 || [...image].some(w=>!P.has(w))) throw Error("isometry");

const W=[...P];
const masks=c.map((_,i)=>W.reduce((m,w,j)=>w&(1<<i)?m|(1n<<BigInt(j)):m,0n));
const pop=v=>{let n=0;while(v){v&=v-1n;n++}return n};
const memo=new Map();
function feasible(S,k){
  const n=pop(S);
  if(n<=1)return true;
  if(n>2**k)return false;
  const key=(S<<4n)|BigInt(k);
  if(memo.has(key))return memo.get(key);
  const yes=masks.some(M=>{
    const T=S&M,t=pop(T);
    return t>0 && t<n && Math.max(t,n-t)<=2**(k-1)
      && feasible(T,k-1) && feasible(S^T,k-1);
  });
  memo.set(key,yes);
  return yes;
}
const all=(1n<<60n)-1n, normalized=all^masks[0];
if(feasible(all,6)||!feasible(all,7)||feasible(normalized,5)||!feasible(normalized,6))
  throw Error("read depth");
```

The recursion tries each nonconstant named bit as the first read and requires both resulting subsets to be distinguishable at depth one less. Bounding their sizes by the number of remaining answer transcripts cannot exclude a successful tree. Thus the computation is a finite decision-tree certificate, not a greedy search.

## Feedback with one false answer: 12 reads for either structured sector

The sharp worst-case adaptive cost for a single sixty-word sector is **12 physical reads**, with one wrong answer permitted and no physical arc reread, provided each named bit has at least three copies. That holds for both structured sectors even at the trivial translation level (each such bit has physical weight 3 or more). This does not repair the two singleton free bits of the whole trivial board.

A state (A,B) is the pair of compatible candidate sets with zero and exactly one mismatch, respectively. For answer sign σ to a named bit, let M_σ be the mask of words with that bit. The successor is (A∩M_σ, (B∩M_σ)∪(A\M_σ)). If k queries remain, prune when (k+1)|A|+|B|>2^k: zero-mismatch words each demand one transcript for no error and k for the position of a single error. Exactly-one-mismatch words each demand one transcript. Early leaves can be padded for this count. A bit constant on A∪B need not be queried: the truthful branch leaves the state unchanged. In particular after three queries of one bit, all remaining candidates agree on its majority value, so a tree using only nonconstant reads never needs more than three physical copies. The following recurrence (append to the replay above) gives depths 10 and 11 impossible and 12 possible. The one-lie transcript bound already excludes 9. The signed chart transports the tree, including every wrong answer.

```js
const noisyMemo=new Map();
function noisy(A,B,k){
  const a=pop(A),b=pop(B);
  if(a+b<=1)return true;
  if(k<=0||(k+1)*a+b>2**k)return false;
  const key=(A<<64n)|(B<<4n)|BigInt(k);
  if(noisyMemo.has(key))return noisyMemo.get(key);
  const C=[];
  for(const M of masks){
    if(!((A|B)&M)||!((A|B)&~M))continue;
    const X=A&M,Y=A^X,U=(B&M)|Y,V=(B&~M)|X;
    const largest=Math.max(k*pop(X)+pop(U),k*pop(Y)+pop(V));
    if(largest<=2**(k-1))C.push([largest,X,U,Y,V]);
  }
  C.sort((a,b)=>a[0]-b[0]);
  const ok=C.some(([,X,U,Y,V])=>noisy(X,U,k-1)&&noisy(Y,V,k-1));
  noisyMemo.set(key,ok);
  return ok;
}
if(noisy(all,0n,10)||noisy(all,0n,11)||!noisy(all,0n,12))
  throw Error("one-error read depth");
```
