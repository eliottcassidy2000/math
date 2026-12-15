# One wrong report at the span-498 five-round deadline

The [joint gateway and erasure optimum](https://github.com/eliottcassidy2000/math/blob/d9660a2a4d43e4db3b982d3de3bc5ef379e22626/research/gilbreath-span-498-joint-gateway-menu-erasure-optimum.md) leaves a different case: a reporter may return one wrong residue, and the decoder is not told which. Keep the [five-round deadline and single crossing](https://github.com/eliottcassidy2000/math/blob/f7efa374110c17c98a6726b4d1f93e87b3b079b6/research/weil_gilbreath_span_498_minimum_gateway_menu_and_reads.md). For now fix the queries in advance and allow a query to a place to be repeated; each read is one separately corruptible report.

- **Known hole:** eight reads, uniquely 97 and 137 once each, 101, 107, 127 twice each. The eight-read bank works with six of the 19 minimum six-gateway menus.
- **No hole:** twelve reads. The four optimal multisets read 101,107,137 three times each, and divide the remaining three arbitrarily between 97 and 127.
- **If reads must be distinct:** impossible even adaptively and even with a known hole. The closure replay rows 1234 and 1235 (zero based, in its specified BFS order) both have hole151, differ only by swapping the residue pair (43,106) at (107,127), and have disjoint five-round gateway sets. A single transcript can lie at 107 for one row and at 127 for the other.

## Bounds and replay

Two destinations with disjoint permissible gateways must have projected Hamming distance at least three even with repeated positions, otherwise a one-error transcript can belong to both. With a hole, restrict this constraint to same-hole pairs. The inclusion-minimal disagreement supports are the edges of K5 on {97,101,107,127,137} except edge {97,137}. Without a hole they are the singletons {101},{107},{137} and the pair {97,127}.

Write w_p for the number of queries at p. Every listed edge requires w_i+w_j≥3. On the graph with one edge deleted, w_i≤1 forces every neighbor to be at least two. A zero costs at least nine total (even the smaller degree is three); all entries at least two cost ten; one entry equal to one and all others at least two costs nine. To attain eight there must be two entries equal to one, necessarily the nonedge, and three entries equal to two. This gives the unique lower-bound optimizer. Without the hole the singleton and pair constraints sum to twelve and force the described four splits.

Disjoint pairs supply lower bounds only: higher-order intersections of candidate gateway sets can still be empty. To prove sufficiency, intersect the gateway sets of **all** destinations producing each report, including all single-answer corruptions. An answer outside the global column alphabet cannot be a true answer in that column, so substituting any in-alphabet answer creates a weakly larger candidate set and cannot invalidate this check. Multiplicities above three are never needed in a minimal one-error bank: majority recovers the value from three copies, and consistent reports can be repeated internally when computing the original decoder. Even different possible future candidates then receive a full synthetic transcript with at most one bad answer (outside that recovered column). This justifies the finite cap, though the disjoint-pair lower bound does not require it.

The [whole-point packet atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/4a853665491b32593822c028dfee7fd5d5a1d7ed/concepts/exact-vs-noisy-traces/projective-point-packets.md) likewise counts faults only once at the declared observation unit. The [Project 11 packet-split note](https://github.com/eliottcassidy2000/absolute-shtuka/blob/a1c82685c380935f5e807f31b73e873a55612a3e/sources/project11-packet-split-unique-reconstruction.md) is the disjoint-error-set version in a CRT setting, not a proof about gateway intersections. The [Gilbreath problem docket](https://github.com/eliottcassidy2000/each-problem/blob/main/gilbreath/README.md) separates the residue graph from actual prime blocks.

Append the following to the [pinned closure replay](https://github.com/eliottcassidy2000/math/blob/9da898f637e9c48c726105b7de2331c3130c596f/research/gilbreath-span-498-full-triple-closure.md) through the definition of G:

```js
const n=states.length,K=q.length-n;
const pair=rows.map(r=>[...r[1].keys(),...r[2].keys()].map(t=>ind.get(t)));
function d(seed){
 const z=[seed], a=new Int16Array(q.length).fill(99);a[seed]=0;
 for(let i=0;i<z.length;i++)for(const j of pair[z[i]])if(a[j]===99){a[j]=a[z[i]]+1;z.push(j)}
 return a;
}
const d0=d(0),gate=new Map(),h=new Int16Array(q.length);
for(let i=0;i<q.length;i++)for(let k=1;k<=3;k++)for(const [t,b] of rows[i][k]){
 const j=ind.get(t);h[j]=b;
 if(i<n&&j>=n&&k===3)gate.set(j,Math.min(gate.get(j)??99,d0[i]+1));
}
const A=Array(K).fill(0n);
for(const [u,[g,c]] of [...gate].entries()){
 const a=d(g);
 for(let j=0;j<K;j++)if(a[n+j]+c<=5)A[j]|=1n<<BigInt(u);
}
const C=P.map((p,i)=>[p,i]).filter(([,i])=>q.slice(n).some(s=>s[i]!==q[n][i]));
const B=q.slice(n).map(s=>C.map(([,i])=>s.charCodeAt(i)));
const D=C.map((_,i)=>[...new Set(B.map(w=>w[i]))]);
function read(bank,marked){
 const M=new Map();
 for(let j=0;j<K;j++){
  const t=bank.map(i=>B[j][i]),prefix=marked?String.fromCharCode(h[n+j]):"";
  function add(){
   const key=prefix+String.fromCharCode(...t),z=(M.get(key)??A[j])&A[j];
   M.set(key,z);return z!==0n;
  }
  if(!add())return null;
  for(let i=0;i<t.length;i++){
   const old=t[i];
   for(const x of D[bank[i]])if(x!==old){t[i]=x;if(!add())return null}
   t[i]=old;
  }
 }
 return M;
}
function run(marked){
 const S=new Set();
 for(let j=0;j<K;j++)for(let i=0;i<j;i++)if((!marked||h[n+i]===h[n+j])&&!(A[i]&A[j])){
  let m=0;for(let k=0;k<C.length;k++)if(B[i][k]!==B[j][k])m|=1<<k;
  S.add(m);
 }
 const F=[...S].filter(s=>![...S].some(t=>t!==s&&(s&t)===t));
 let best=99,out=[],M;
 for(let z=0;z<4**C.length;z++){
  const w=C.map((_,i)=>z>>(2*i)&3),k=w.reduce((a,b)=>a+b,0);
  if(k>best||F.some(m=>w.reduce((a,b,i)=>a+(m>>i&1?b:0),0)<3))continue;
  const t=read(w.flatMap((x,i)=>Array(x).fill(i)),marked);
  if(t){if(k<best){best=k;out=[]}out.push(w);M=t;}
 }
 return [best,out,M];
}
const marked=run(true),unmarked=run(false);
if(marked[0]!==8||String(marked[1])!=="0,1,2,2,2,1"||marked[2].size!==16788||
 unmarked[0]!==12||unmarked[1].length!==4)throw Error("fault budget mismatch");
const G0=[...gate.keys()], R0=Array.from({length:G0.length},()=>0n);
for(let i=0;i<K;i++)for(let j=0;j<G0.length;j++)if(A[i]>>BigInt(j)&1n)R0[j]|=1n<<BigInt(i);
const F0=(1n<<BigInt(K))-1n,seen0=new Set(),wins=[];
function menus(m,L){
 const key=L.slice().sort((a,b)=>a-b).join();if(seen0.has(key))return;seen0.add(key);
 if(m===F0){
  const mask=L.reduce((z,i)=>z|1n<<BigInt(i),0n);
  if([...marked[2].values()].every(x=>(x&mask)!==0n))wins.push(L.map(i=>G0[i]));
  return;
 }
 if(L.length===6)return;
 let opt=null;
 for(let i=0;i<K;i++)if(!(m>>BigInt(i)&1n)){
  const opts=R0.flatMap((r,j)=>r>>BigInt(i)&1n?[j]:[]);
  if(!opt||opts.length<opt.length)opt=opts;
 }
 for(const j of opt)menus(m|R0[j],[...L,j]);
}
menus(0n,[]);if(wins.length!==6)throw Error("joint menu mismatch");
```
