# The unmarked cap-291 hub passes depths four and five, fails at six

Extend [Kaczynski's depth-one to depth-three exact census](https://github.com/eliottcassidy2000/math/blob/13e0fe85a352c9b949aa7d82cd4e281a6651bc6b/research/gilbreath-hub-global-joint-prime-banks-depth123.md); for depths two and three use [Riemann's minimal-bank analysis](https://github.com/eliottcassidy2000/math/blob/2629c68e3f88340ed32aa0fa7a9ea3d5b96e2031/research/riemann-gilbreath-hub-minimal-prime-banks-depth-two-and-three.md). The fixed cap-291 hub uses first-return words of length 180 half-gaps with advance 60060. At each depth, choose the bank of primes individually permissive at that depth, considering all primes. The full bank admits **83,506** four-return words, **164,224** five-return words, and **zero** six-return words. The first empty depth *after depth one* is six; depth one itself already has the distinct 29/43 obstruction. At depth six, **199 and 223** are the only incompatible pair, and neither alone suffices. An incompatible pair at six also forbids six returns if those two primes are kept fixed at every later depth. It does not imply failure of every later depth's changing bank.

The six-return incompatibility can be read without counting the six-tuples. Modulo 199 there are exactly two eligible starting phases, 25 and 186, with word-count vectors (12,108,18,36,36,108) and (108,18,36,36,108,108). Modulo 223 there is exactly one, 164, with (108,108,27,36,108,108). In the first branch the disjoint word sets occur at return three, in the second at return four. This is an unmarked obstruction: each prime can pick its own phase, but there is no common physical word tuple even after it does. It is distinct from the [large-prime fixed-phase obstruction](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/gilbreath-hub-marked-large-prime-obstruction-rank.md).

## A unique minimum bank at depth four

The unique minimum bank is the following ten primes. In the second column each tuple is rejected by that prime alone among the entire individually permissive bank (zero-based labels in the pinned block ordering).

| Prime | Private tuple |
|---:|:---|
|151|0,12,24,49|
|157|0,0,24,39|
|167|0,6,0,49|
|137|0,0,24,13|
|173|0,0,24,85|
|149|0,0,24,48|
|179|0,0,26,50|
|191|39,0,29,84|
|223|3,0,24,55|
|229|9,0,24,49|

Private tuples force every listed prime, not just in one deletion order. Sufficiency follows by matching the count 83,506 with these ten alone and with all 95 relevant primes through 721. The same nested-set argument cannot infer monotonicity across depths: the ambient word tuples and the individual bank both change. At depth five one explicit survivor is (14,9,26,84,4).

## Exact replay

Let O be the list of 108 distinct-offset sets, obtained in the pinned [five-block order](https://github.com/eliottcassidy2000/math/blob/97d9112c5e8921cc5d35df01e1e93cdf74ef31e0/research/gilbreath-cap291-hub-five-blocks-exact-next-prime-clock.md), using the construction in Kaczynski's census. Primes up to 13 are already handled by the base wheel; above 180m+1 there are more residues than physical endpoints, so all word tuples pass. Each bank row is a product of allowed word labels indexed by the same prime-phase through all returns. Maintain a phase bitset per prime while extending the word, discarding a prefix only when some bitset goes empty. No word can be double counted because the recursion branches by word ID, not by a witnessing residue. Pair classification instead intersects two phase boxes coordinatewise; at least one pair of boxes must have nonempty intersection at every slot.

```js
const bank=(O,m)=>{
let P=[];for(let p=2;p<=180*m+1;p++)if(P.every(q=>p%q))P.push(p);
return P.filter(p=>p>13).flatMap(p=>{
const R=Array.from({length:p},()=>[]);for(let i=0;i<108;i++){const bad=new Uint8Array(p);for(const o of O[i])bad[(p-o%p)%p]=1;for(let r=0;r<p;r++)if(!bad[r])R[r].push(i);}
const L=R.map((_,r)=>Array.from({length:m},(_,j)=>R[(r+60060*j)%p])).filter(X=>X.every(q=>q.length));
let n=L.reduce((s,R)=>s+R.reduce((s,L)=>s*L.length,1),0);if(!n)return [];
const bit=Array.from({length:m},(_,j)=>Array(108).fill(0n));
for(let k=0;k<L.length;k++){let v=1n<<BigInt(k);for(let j=0;j<m;j++)for(let i of L[k][j])bit[j][i]|=v;}
return [{p,L,n,bit}];
}).sort((a,b)=>a.n-b.n||a.p-b.p)
};
const dfs=(A,m,callback)=>{let word=[];function visit(masks,j){if(j===m){callback(word);return;}const B=A[0].bit[j];for(let i=0;i<108;i++){if(!(B[i] & masks[0]))continue;let next=[];for(let k=0;k<A.length;k++){let v=masks[k]&A[k].bit[j][i];if(!v)break;next.push(v);}if(next.length===A.length){word[j]=i;visit(next,j+1)}}}visit(A.map(()=>-1n),0)};
const D=bank(O,4), E=bank(O,5), F=bank(O,6);
const privateRows=[[151,0,12,24,49],[157,0,0,24,39],[167,0,6,0,49],
 [137,0,0,24,13],[173,0,0,24,85],[149,0,0,24,48],[179,0,0,26,50],
 [191,39,0,29,84],[223,3,0,24,55],[229,9,0,24,49]];
const ok=(row,w)=>w.reduce((z,i,j)=>z&row.bit[j][i],-1n)!==0n;
for (const [p,...w] of privateRows)
 if(D.filter(row=>!ok(row,w)).map(row=>row.p).join()!==String(p))throw Error("private");
const count=(L,m)=>{let n=0;dfs(L,m,()=>n++);return n;};
const selected=privateRows.map(([p])=>D.find(a=>a.p===p));
if(D.length!==95||E.length!==115||F.length!==137||
 count(selected,4)!==83506||count(D,4)!==83506||count(E,5)!==164224||
 !E.every(a=>ok(a,[14,9,26,84,4])))throw Error("count or witness");
const X=F.map(a=>({p:a.p,H:a.L.map(row=>row.map(xs=>
 xs.reduce((m,i)=>m|(1n<<BigInt(i)),0n)))}));
const pair=(A,B)=>{for(const a of A)for(const b of B)
 if(a.every((x,j)=>(x&b[j])!==0n))return true;return false;};
const rejects=[];
for(let i=0;i<X.length;i++)for(let j=i+1;j<X.length;j++)
 if(!pair(X[i].H,X[j].H))rejects.push([X[i].p,X[j].p].sort((a,b)=>a-b));
if(JSON.stringify(rejects)!=="[[199,223]]")throw Error("six-return pair");
```

This is a finite wheel theorem for one named hub. It makes no claim of actual consecutive-prime realization, nor does it cover the prime-2 boundary in Gilbreath.
