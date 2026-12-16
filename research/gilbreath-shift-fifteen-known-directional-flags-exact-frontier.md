# Known error direction halves the read toll on the pinned shift-15 certificates

**Exact finite result.** Use the four pinned shift-15 CRT classes, four actual lost divisor buckets, no report erasures, and separate known caps a false alarms (0→1) and b hidden losses (1→0). All three splits of a+b=2 yield exactly the same eleven feasible count profiles at storage up through 562 as the [arbitrary-two-flag frontier](https://github.com/eliottcassidy2000/math/blob/2e6fcef1370cdbc0cfda7006b5b22f257f07118c/research/gilbreath-shift-fifteen-joint-two-false-flag-frontier.md). The joint storage enumeration is new here; see also the [independent pinned-profile read calculations](https://github.com/eliottcassidy2000/math/blob/00b3f4c915e393a67423fcaf0baa67a6fcf37fda/research/littlewood-gilbreath-shift-fifteen-directional-four-class-flag-budgets.md). The exact read budgets differ:

| Caps (false alarms, hidden losses) | 561: adaptive / fixed | 562: adaptive / fixed |
|:---|:---:|:---:|
| (0,2) | 6 / 6 | 3 / 3 |
| (1,1) | 5 / 6 | 3 / 3 |
| (2,0) | 4 / 6 | 3 / 3 |
| 2 total, split unknown | 9 / 11 | 6 / 6 |

At 563 a preselected class is safe without reading. Below 561 no feasible bank exists for any row. At **any split with a+b≥3**, 563 is necessary, regardless of feedback. These are only the four pinned starts; [other starts can avoid reading at smaller storage](https://github.com/eliottcassidy2000/math/blob/6b2f372286dbd119ca8ed0e1b1e9a786faee37be/research/gilbreath-shift-fifteen-560-reserves-with-zero-flags.md).

## Why the split still cannot rescue the third false flag

For each of the eleven profiles there are two loss words, each of weight four, sharing one marked prime, whose failure sets together cover all four classes. This follows from the [conflict-pair census](https://github.com/eliottcassidy2000/math/blob/39eabe432499df57f5a983f114b95f57f3ec1af5/research/weil-gilbreath-four-class-flags-pair-obstructions-and-six-bank-factorization.md) and is verified in the replay below. Keep the common prime and exactly a of each of the two exclusive triples. For either true word, the resulting report has a false alarms and 3−a hidden losses. Both conflicting worlds remain possible after every flag is read. Since any split of at least three dominates a split of two, no lower-storage profile omitted by the table can work.

## Calculation and replay

For a proposed reserve count profile, choose one dangerous support for each class. Supports whose size exceeds four cannot be realized by four actual losses. Actual supersets of a dangerous support also matter in the initial feasibility test if the support is below size four. In the search below, add arbitrary extra true losses implicitly: for a candidate received set R, the least possible false-negative count for a support S is |S minus R|, and the least possible false-positive count is max(0, |R minus S|−(4−|S|)). These two bounds can be attained together by adding true losses from R only. This reduces admissibility to checking subsets of the union of the four chosen supports: outside that union a received one can only hurt. For feasible profiles all dangerous words have full size four, so the two-direction read recursion then works on the exact worlds without an extension step.

Copy the frontier's common-bank setup, then its append-only replay through the end of optimize (excluding readGrouped and everything thereafter). Replace its existing function noise by the new function noise and the preceding cap initialization below. Append the rest of this block, starting at function readAsym, after optimize. The original cost and match search is unchanged; it still proves minimum storage, rather than assuming the arbitrary-two-flag profile list.

```js
let FP=0,FN=0;
function noise(a,r){
 for(const {idx,parts,js,single,counts,b} of tuples){
  const q=js.map((j,k)=>a[j]+single[k]);if(q.some(v=>v>r))continue;
  const allowance=q.map(v=>FP+r-v);
  if(!FN){const size=b+idx.reduce((s,i)=>s+a[i],0);if(q.every((v,j)=>size-v<=allowance[j]))return false;continue;}
  if(!FP&&q.every(v=>v===r)){if(q.every(v=>v-counts[15]-(idx.length===1?a[idx[0]]:0)<=FN))return false;continue;}
  const n=counts.slice();for(let i=0;i<idx.length;i++)n[parts[i]]+=a[idx[i]];
  const m=[];for(let i=1;i<16;i++)for(let c=0;c<n[i];c++)m.push(i);
  const hits=[0,0,0,0], lo=Math.max(...q)-FN,hi=r+FP;
  function go(i,h){
   if(h>=lo&&hits.every((v,j)=>h-v<=allowance[j]&&q[j]-v<=FN))return true;
   if(h>=hi)return false;
   for(let k=i;k<m.length;k++){
    for(let j=0;j<4;j++)hits[j]+=(m[k]>>j&1);
    if(go(k+1,h+1))return true;
    for(let j=0;j<4;j++)hits[j]-=(m[k]>>j&1);
   }
   return false;
  }
  if(go(0,0))return false;
 }
 return true;
}
function readAsym(V,a,r,fp,fn,omit=[]){
 const supp=[0,1,2,3].map(i=>V.map(([x,b],j)=>[x,[...b[i],...Array.from({length:a[j]},(_,k)=>10000+100*j+k)]]).filter(([x,S])=>S.length<=r));
 if(supp.flat().some(([x,S])=>S.length!==r))throw Error('unsupported smaller');
 const worlds=[...new Map(supp.flat().map(([x,S])=>[S.join(),S])).values()];
 const fail=worlds.map(S=>supp.reduce((b,ss,i)=>b|(ss.some(([x,T])=>T.join()===S.join())?1<<i:0),0));
 const labels=[...new Set(worlds.flat())],all=(1<<worlds.length)-1,G=new Map();
 for(const q of labels){if(omit.includes(q))continue;const mask=worlds.reduce((m,S,i)=>m|(S.includes(q)?1<<i:0),0);if(mask===all||mask===0)continue;if(!G.has(mask))G.set(mask,[]);G.get(mask).push(q);}
 const g=[...G].sort((a,b)=>b[1].length-a[1].length),M=g.map(([mask])=>mask),A=g.map(([m,L])=>L.length);
 const step=[];let S=1;for(const a of A){step.push(S);S*=a+1;}
 const dead=Array(1<<worlds.length).fill(false);
 for(let n=1;n<dead.length;n++){let f=0;for(let i=0;i<worlds.length;i++)if(n>>i&1)f|=fail[i];dead[n]=f===15;}
 const cols=(R)=> M.map((m,i)=>[m,i]).filter(([m,i])=>Math.floor(R/step[i])%(A[i]+1));
 const cache=new Map();
 function adapt(V,R,d){
  const B=V.reduce((a,b)=>a|b,0);if(!dead[B])return true;
  if(!d)return false;
  const key=V.join()+"/"+R+"/"+d;if(cache.has(key))return cache.get(key);
  for(const [m,i] of cols(R)){
   const X=V.map((a,i)=>(a&m)|((i>=fn+1?V[i-fn-1]:0)&~m)),Y=V.map((a,i)=>(a&~m)|((i%(fn+1)?V[i-1]:0)&m));
   if(adapt(X,R-step[i],d-1)&&adapt(Y,R-step[i],d-1)){cache.set(key,true);return true;}
  }
  cache.set(key,false);return false;
 }
 let depth=0;while(depth<=labels.length&&!adapt([all,...Array((fp+1)*(fn+1)-1).fill(0)],S-1,depth))depth++;
 function check(M){
  const H=new Map();
  for(let i=0;i<worlds.length;i++){
    const q=M.reduce((a,m,j)=>a|((m>>i&1)<<j),0);
    function go(j,p,n,x){const f=(H.get(x)??0)|fail[i];if(f===15)return false;H.set(x,f);for(let k=j;k<M.length;k++){const v=x>>k&1;if(v?n:p)if(!go(k+1,p-(1-v),n-v,x^1<<k))return false;}return true;}
    if(!go(0,fp,fn,q))return false;
  }
  return true;
 }
 const pick=[];
 function fixed(i,d){
  if(i===A.length)return d===0&&check(pick.flatMap((v,j)=>Array(v).fill(M[j])))?pick.slice():null;
  for(let v=0;v<=Math.min(d,A[i]);v++){pick.push(v);const z=fixed(i+1,d-v);pick.pop();if(z)return z;}return null;
 }
 if(depth>labels.length)return {impossible:true,groups:g.map(([m,L])=>L)};
 let fi=depth,VV=null;while(fi<=labels.length&&!(VV=fixed(0,fi)))fi++;
 const allFixed=[];function allF(i,d){if(i===A.length){if(d===0&&check(pick.flatMap((v,j)=>Array(v).fill(M[j]))))allFixed.push(pick.slice());return;}for(let v=0;v<=Math.min(d,A[i]);v++){pick.push(v);allF(i+1,d-v);pick.pop();}}allF(0,fi);
 return {a,depth,fi,groups:g.map(([m,L])=>L),sel:VV,allFixed,worlds,fail,states:cache.size};
}


const V=W.map(([x,b])=>[x,b.map(m=>P.filter((_,i)=>(m>>i)&1))]);
const ref=[[6,6,5,3,3,6,6,3,3,5,6],[5,5,5,3,3,5,5,3,3,5,5],[4,4,4,3,3,4,4,3,3,4,4]];
let key;
for(const [fp,fn] of [[0,2],[1,1],[2,0]]){
 FP=fp;FN=fn;
 const {ALL:o,best}=optimize(4);if(best!==561||o.length!==11)throw Error("store");
 const k=JSON.stringify(o.map(({a,cost})=>[a,cost]));if(key&&k!==key)throw Error("profiles");key=k;
 o.forEach(({a,cost},i)=>{
  const z=readAsym(V,a,4,fp,fn);
  const fixed=[3,4,7,8].includes(i)?3:6;
  if(z.depth!==ref[fp][i]||z.fi!==fixed)throw Error([fp,fn,i,cost,z.depth,z.fi]);
  if(!z.worlds.some((x,j)=>z.worlds.some((y,k)=>x.length===4&&y.length===4&&x.filter(t=>y.includes(t)).length===1&&(z.fail[j]|z.fail[k])===15)))throw Error("pair");
 });
}
```
