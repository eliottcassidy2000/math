# The cap-291 hub re-enters after its six- and seven-return failures

The depth-specific joint prime bank fails at six and seven returns, but **passes again at eight, nine and ten**. Through depth 30 the full pattern is:

| Depths | Joint status |
|---|---|
| 1 | empty |
| 2–5 | nonempty |
| 6–7 | empty |
| 8–10 | nonempty |
| 11–12 | empty |
| 13 | nonempty |
| 14 | empty |
| 15 | nonempty |
| 16–17 | empty |
| 18–25 | nonempty |
| 26 | empty |
| 27–30 | nonempty |

These are projected word languages for the fixed cap-291 hub, not actual consecutive primes. Each depth tests only primes individually permissive there, so the bank changes with depth. The [depth-three bank](https://github.com/eliottcassidy2000/math/blob/13e0fe85a352c9b949aa7d82cd4e281a6651bc6b/research/gilbreath-hub-global-joint-prime-banks-depth123.md) and [depth-four-to-seven census](https://github.com/eliottcassidy2000/math/blob/6bf2c2b5ad56f43a309b6c68ba287f2819db7cea/research/gilbreath-hub-depth-four-seven-joint-prime-banks.md) give the first seven rows' underlying exact word counts, independently reproduced here.

The unique inconsistent pairs at depths 11, 12, 14, 16 and 26 are respectively **{331,353}, {283,359}, {397,587}, {571,677}, {709,757}**. At depth 17 all pairs pass; the only inconsistent triples are **{467,541,677}** and **{463,593,677}**. These are minimum-cardinality certificates, not a classification of larger inclusion-minimal banks.

## How to count without enumerating 108^m words

Use the [five replaceable blocks with invariant offsets](https://github.com/eliottcassidy2000/math/blob/97d9112c5e8921cc5d35df01e1e93cdf74ef31e0/research/gilbreath-cap291-hub-five-blocks-exact-next-prime-clock.md). For a fixed residue r, each of the 5m choice coordinates retains a subset of its two or three options. A mandatory endpoint hit kills the whole box. Otherwise the admissible choices for a given p,r form an exact product box; the offsets are translated by 60,060j on return j. For a given prime take the union over r. Distribute intersection over these unions by intersecting boxes coordinatewise and discard any empty coordinate. This computes the projected language, in contrast to intersecting individually optimal phases. Primes p>180m+1 cannot forbid any word, since there are only 180m+1 physical endpoints per tuple.

Count the **union**, not the sum of box sizes. For one named coordinate, branch on its actual label, keep only compatible boxes, then drop that coordinate. The label branches are disjoint, and identical projected families can share counts. Independently expanding the final 12,713 and 4,885 exact distinct boxes at depths four and five into sets of label tuples gives the same 83,506 and 164,224.

At depth seven the two allowed boxes for 241 clash with the one box each for 199 and 263 in two different coordinates. At fixed phase the [rank-three obstruction](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/gilbreath-hub-marked-large-prime-obstruction-rank.md) has a simpler interpretation: three choices in one block are removed separately. In the depth-specific problem the alternative phases have to be ruled out before an incompatibility can be claimed.

## Replay

Use the `blocks` output of the linked five-block replay. Each group of three bits records the allowed option labels of a physical coordinate (not a prime). `prepare` provides the prime banks; a full box makes a prime trivial. Its output can also be reused for the witness DFS, which selects the bank with fewest surviving boxes and skips banks that contain the current whole box. A nonzero returned box is a certificate for every individually permissive prime; an exhausted tree is an emptiness proof.

```js
function prepare(blocks,m){
const D=blocks.filter(b=>b.length>1), B=blocks.filter(b=>b.length===1).flat(2), k=D.length;
const P=[];for(let p=2;p<=180*m+1;p++)if(P.every(q=>p%q))P.push(p);
const full=D.reduce((v,b,i)=>v|(BigInt((1<<b.length)-1)<<BigInt(3*i)),0n);
const dim=(1n<<BigInt(3*k*m))-1n;
let banks=[];
for(const p of P.filter(p=>p>13)){
 let F=new Array(p).fill(full);
 for(const o of B)F[(p-o%p)%p]=0n;
 D.forEach((b,i)=>b.forEach((C,j)=>{const t=~(1n<<BigInt(3*i+j));for(const o of C)F[(p-o%p)%p]&=t;}));
 F=F.map(f=>D.every((_,i)=>((f>>BigInt(3*i))&7n))?f:0n);
 const H=new Set();
 for(let r=0;r<p;r++){
  let v=0n;for(let j=0;j<m;j++){const f=F[(r+60060*j)%p];if(!f){v=0n;break;}v|=f<<BigInt(3*k*j);}
  if(v)H.add(v);
 }
 if(H.size)banks.push([p,[...H]]);
}
const whole=Array.from({length:m},(_,j)=>full<<BigInt(3*k*j)).reduce((a,b)=>a|b);
const M=Array.from({length:k*m},(_,i)=>7n<<BigInt(3*i));
const nz= x=>{ if(!x)return false;const t=(x|(x>>1n)|(x>>2n)) & anchor;return t===anchor; };
const anchor=M.reduce((a,b)=>a|(b/7n),0n);
const sz=x=>M.reduce((n,z)=>{let s=x&z;let c=0;while(s){s&=s-1n;c++;}return n*BigInt(c);},1n);
banks=banks.filter(([p,H])=>!H.includes(whole));banks.sort((a,b)=>{const sum=H=>H.reduce((n,x)=>n+sz(x),0n);const d=sum(a[1])-sum(b[1]);return d<0n?-1:d>0n?1:a[0]-b[0]});
return {banks,whole,nz,sz,M,P};}
function solver(blocks,m){const {banks,whole,nz}=prepare(blocks,m);let S=[whole], steps=[];
for(const [p,H] of banks){
 const T=new Set();for(const s of S)for(const h of H){const x=s&h;if(nz(x))T.add(x);}
 const next=[...T];
 if(S.length!==T.size || S.some(s=>!T.has(s)))steps.push([p,T.size]);
 S=next;if(!S.length)break;
}
return {S};}
function count(S,d){
const seen=new Map();function rec(S,i){
if(!S.length)return 0n;if(!i)return 1n; 
const frames= ~(7n<<(BigInt(i-1)*3n)), idx=BigInt(i-1)*3n;
const H=[new Set(),new Set(),new Set()];
for(const s of S){const a=Number((s>>idx)&7n),z=s&frames;for(let j=0;j<3;j++)if(a&(1<<j))H[j].add(z);}
let n=0n;
for(const T of H){if(!T.size)continue;const L=[...T].sort((a,b)=>a<b?-1:a>b?1:0);const key=L.map(x=>x.toString(36)).join(",");let c=seen.get(key);if(c===undefined){c=rec(L,i-1);seen.set(key,c);}n+=c;}
return n;
}return rec(S,d);
}
function core(sys,depth){
const {banks,whole,nz}=sys;
function exists(ids){
 function go(s,j){if(j===ids.length)return s;for(const h of banks[ids[j]][1]){const n=s&h;if(nz(n)){const b=go(n,j+1);if(b)return b;}}return 0n;}
 return go(whole,0);
}
let C=[],N=0;function walk(J,i){if(J.length===depth){N++;if(!exists(J))C.push(J.map(j=>banks[j][0]).sort((a,b)=>a-b));return;}for(let j=i;j<=banks.length-depth+J.length;j++)walk([...J,j],j+1);}
walk([],0);return [N,C,exists];
}
function witness({banks,whole,nz},cap=1e5){
 let calls=0;
 function dfs(x,B){if(++calls>cap)throw Error("cap");
 let k=-1,L, next=[];
 for(const [p,H] of B){
  if(H.some(h=>(h&x)===x))continue;
  const G=[...new Set(H.map(y=>x&y).filter(nz))];if(!G.length)return 0n;
  if(!L||G.length<L.length){if(L)next.push([k,L]);k=p;L=G;}else next.push([p,G]);
 }
 if(k<0)return x;for(const y of L){const z=dfs(y,next);if(z)return z;}return 0n;
 }try{return [dfs(whole,banks).toString(8),calls];}catch(e){return [e.message,calls];}
}
for(const [m,want] of [0,32,14444,83506,164224,0,0].entries()) {
 const q=solver(blocks,m+1);
 if(count(q.S,5*(m+1))!==BigInt(want))throw Error("count "+(m+1));
}
for(const [m,d,want] of [[6,2,[[199,223]]],[7,2,[]],[7,3,[[199,241,263]]],[11,2,[[331,353]]],[12,2,[[283,359]]],[14,2,[[397,587]]],[16,2,[[571,677]]],[17,2,[]],[17,3,[[467,541,677],[463,593,677]]],[26,2,[[709,757]]]]) {
 const F=prepare(blocks,m);
 if(JSON.stringify(core(F,d)[1])!==JSON.stringify(want))throw Error("core "+m+"/"+d);
}
const dead=new Set([11,12,14,16,17,26]);
for(let m=8;m<=30;m++){
 const q=prepare(blocks,m);
 const [w]=witness(q);
 if(w==="cap"||(w==="0")!==dead.has(m))throw Error("witness "+m);
 if(w==="0")continue;
 // Check a concrete tuple independently against the uncompressed offsets.
 const digits=w.split("").reverse().map(Number), O=new Set();
 for(let j=0;j<m;j++){
  let a=5*j;
  for(const B of blocks){
   const i=B.length===1?0:[0,1,2].find(i=>digits[a]&(1<<i));
   if(B.length>1)a++;
   for(const o of B[i])O.add(o+60060*j);
  }
 }
 for(const [p] of q.banks)
  if(new Set([...O].map(o=>o%p)).size===p)throw Error("offset witness "+m+"/"+p);
}

```

Atlas inputs: [mandatory offset clock](https://github.com/eliottcassidy2000/abstract-structures/blob/4e2f7bc32faef0426880620d5edabe4a5f6fa657/concepts/fixed-fiber-ledger/gilbreath-hub-mandatory-offset-clock.md), [coherence versus cost](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/coherence-vs-cost/README.md), and [sieve switches as physical-label interactions](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/hidden-mixed-direction/signed-sieve-bipartite-covers.md).
