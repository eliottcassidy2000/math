# An optimal mixed-fault seam decoder fits in a minimum 20-depth pool

**Finite-exact.** For the 2,048 binary cap-30 seams, a single decoder corrects one wrong reply plus one flagged erasure using **at most 16 reads from a shared pool of exactly 20 physical depths**. These two optima are attained simultaneously. The existing [mixed-fault decoder](https://github.com/eliottcassidy2000/math/blob/0681b0096de3308c1ae7de8351d6bec46773bb29/research/gilbreath-cap30-adaptive-seam-complete-mixed-fault-budgets.md) gives the sharp per-run budget; the new constraint here is that *every* branch, including all 11 early-erasure branches, stays inside one minimum [distance-four bank](https://github.com/eliottcassidy2000/math/blob/2ced043012009fbb20fbffd9d4913b997e8b2c02/research/gilbreath-cap30-seam-distance-four-sharp-twenty-taps.md).

* Physical pool: `20, 30, 32, 62, 69, 77, 78, 84, 93, 94, 104, 106, 108, 110, 114, 118, 120, 122, 124, 126`.
* First 11 depths: `20, 30, 32, 62, 84, 93, 104, 110, 114, 122, 124`.
* If one is erased, replace the missing depth using this corresponding list: `120, 77, 77, 69, 94, 69, 69, 78, 78, 78, 77`. Read the replacement after the first bank. On branches without an early erasure, keep the original basis and leave an erasure available in the suffix.
* Solve for the provisional seam from the 11 successful bits. Relative to it, the candidates are the zero correction with its lie unspent, and the 11 single basis-bit corrections with their lie spent. The replay builds the suffix once for each basis by requiring equal binary transcript weights and disallowing any repeat depth. When an erasure is still possible, the same test must also succeed after removing the queried depth without consuming a successful bit. Four successful suffix bits suffice.

**Why both bounds are sharp.** An adversary can erase the first query, after which the one-lie sphere bound needs at least 15 binary replies. A pool with fewer than 20 depths is forbidden independently of the per-run budget: if it supported any correct adaptive protocol, reading the entire pool once would simulate that protocol, contrary to the sharp fixed-budget 20-depth lower bound. Equivalently, any pool of distance below four contains a pair whose disputed depths can be split between the erasure and the two candidates' lie allowances, yielding a common transcript. It is not automatic that a minimum pool supports a minimum-depth adaptive tree; the displayed witness establishes compatibility for this family.

The replay checks every seam and every fault placement, deduplicating positions after early leaves. It obtains **489,472 distinct terminal transcripts**, with no ambiguity and no branch taking more than 16 reads. This is a result about the synthetic seam, not the gap tape or Gilbreath's conjecture.

```js
const W=[..."12122122111225515212521112212152521511211122121151525111212221211515252555515252555515255551555515555152525555155255515555155555"].map(Number),J=[12,19,31,51,68,77,79,86,103,105,113];
function taps(m){
 let r=W.slice();for(let i=0;i<11;i++)if(m>>i&1){let j=J[i];[r[j],r[j+1]]=[r[j+1],r[j]];}
 let a=4,A=[];for(let t=0;t<=129;t++){
  A.push(a);a=Math.abs(a-6*r[0]);
  r=r.map((x,i)=>Math.abs(x-r[(i+1)%128]));
 }return A;
}
const T=Array.from({length:2048},(_,i)=>taps(i));
const pc=x=>{let n=0;for(;x;x&=x-1)n++;return n;};
const masks=T[0].map((v,t)=>J.reduce((m,_,i)=>m|(+(T[1<<i][t]!==v)<<i),0));

const pool=[20,30,32,62,69,77,78,84,93,94,104,106,108,110,114,118,120,122,124,126], B=[20,30,32,62,84,93,104,110,114,122,124];
const nz=pool.map(t=>[masks[t],t]),rm=masks;
function suffix(B, omitted, erasure){
 const span=new Map([[0,0]]);
 for(let j=0;j<11;j++){
  const m=rm[B[j]];
  if(span.has(m))return null;
  for(const [a,b] of [...span])span.set(a^m,b|(1<<j));
 }
 const candidates=pool.filter(t=>t!==omitted&&!B.includes(t)).map(t=>[t,span.get(rm[t])<<1]);
 function seek(clean,spent,left,e,used){
  const C=clean|spent;
  if((C&(C-1))===0)return [];
  if(!left)return null;
  for(let i=0;i<candidates.length;i++){
   if(used>>i&1)continue;
   const [t,h]=candidates[i], u=used|1<<i;
   const A=clean&~h, B=clean&h, X=(spent&~h)|B, Y=(spent&h)|A;
   if(pc(X)+left*pc(A)!==2**(left-1)||pc(Y)+left*pc(B)!==2**(left-1))continue;
   const z=seek(A,X,left-1,e,u);if(z===null)continue;
   const o=seek(B,Y,left-1,e,u);if(o===null)continue;
   const f=e?seek(clean,spent,left,0,u):[];
   if(f!==null)return [t,z,o,f];
  }
  return null;
 }
 return seek(1,4094,4,erasure,0);
}
function overall(B){
 const p=suffix(B,-1,1), alt=[];
 if(!p)return null;
 for(let j=0;j<11;j++){
  let hit=null;
  for(const t of pool)if(!B.includes(t)){
   const S=B.slice();S[j]=t;
   const q=suffix(S,B[j],0);
   if(q!==null){hit=[t,q];break;}
  }
  if(!hit)return null;
  alt.push(hit);
 }
 return [B,p,alt];
}
const result=overall(B);
if(!result)throw Error("no protocol");
const [,tree,alts]=result;
const dot=(x,t)=>pc(x&masks[t])&1;
for(let t=0;t<130;t++) {
 if(new Set(T.map(row=>row[t])).size>2) throw Error("alphabet");
 for(let x=0;x<2048;x++) if(+(T[x][t]!==T[0][t])!==dot(x,t))throw Error("affine");
}
const invert=A=>{
 const inv=new Int16Array(2048).fill(-1);
 for(let x=0;x<2048;x++) {
  const i=A.reduce((b,t,j)=>b|(dot(x,t)<<j),0);
  if(inv[i]>=0)throw Error("basis collision");
  inv[i]=x;
 }
 return inv;
};
const inv=[invert(B),...alts.map(([t],j)=>invert(B.map((q,i)=>i===j?t:q)))];
const seen=new Map();
let max=0;
for(let x=0;x<2048;x++)for(let erase=-1;erase<16;erase++)for(let lie=-1;lie<16;lie++){
 if(erase>=0&&erase===lie)continue;
 let step=0, key=1, used=0;
 const read=t=>{
  const i=pool.indexOf(t);
  if(i<0||(used>>i&1)||step>=16)throw Error("physical budget");
  used|=1<<i;
  const r=step===erase?2:dot(x,t)^(step===lie?1:0);
  step++;key=3*key+r;return r;
 };
 let packed=0,miss=-1;
 for(let j=0;j<11;j++){const r=read(B[j]);if(r===2)miss=j;else packed|=r<<j;}
 let P=tree;
 if(miss>=0){const [t,Q]=alts[miss];packed|=read(t)<<miss;P=Q;}
 const z=inv[miss+1][packed];
 while(P.length){const r=read(P[0]);P=P[1+(r===2?2:r^dot(z,P[0]))];}
 if(seen.has(key)&&seen.get(key)!==x)throw Error("ambiguous transcript");
 seen.set(key,x);max=Math.max(max,step);
}
if(max!==16||Math.min(...Array.from({length:2047},(_,i)=>pool.reduce((n,t)=>n+dot(i+1,t),0)))!==4)throw Error("bound");
if(seen.size!==489472)throw Error("transcript count");
```
