# Marked raw Petersen shore: six wraps with feedback, ten for a fixed five-read bank

For the first 30-wrap affine placement, retain the marked shore {0,2,3,5,6}, mask 109, and its complement. The hidden table may be any of the ten lower or ten upper orders. An adversary may give one wrong bit, and physical cells cannot be reused. **On both rails, the first cap for five adaptive reads is six wraps. The first cap for five fixed reads, or four adaptive reads, is ten wraps.** A cap W means that products satisfy P<(W+1)M. This answers the smaller-cap question after [the four-cell marked-shore construction](https://github.com/eliottcassidy2000/math/blob/47c75b4092e7e9a5b7f444820a4b467b691d2f77/research/collatz-thirty-wrap-marked-shore-four-raw-parity-reads.md). It is not a claim that four fixed reads work at ten.

I used the [same affine family and raw response convention as the two-wrap census](https://github.com/eliottcassidy2000/math/blob/b4b4af5a9d111a4ced3e68174320d2f07585464d/research/collatz-two-wrap-raw-petersen-scale-and-class-budgets.md). A raw column is its twenty wrap-count parity bits, after removing the known product parity. Sweep all affine endpoint pairs and retain all columns below the cap, without requiring them to be Petersen edges or to have a flip in any lower/upper pair.

The fixed test searches for up to five columns, with multiplicity, meeting every opposing pair at least three times. It branches on a still-deficient opposing pair and tries each of its separating columns; any solution must extend by at least one such column. The adaptive test keeps zero-lie and one-lie masks and tries each column at both possible replies; every opposing pair needs at least one more distinguishing reply than its two remaining lie allowances combined. For negative tests I allow arbitrary repetition of columns in the adaptive model and grant up to three distinct copies of every column in the fixed model (four never helps distance three), even for columns occurring only in a bounded-width strip. This favors a hypothetical decoder. The negative caps 5 and 9 are excluded this way, as applicable, so all lower caps are excluded by monotonicity.

For positive tests, restrict to columns from open leading-slope intervals, which have widths proportional to M. Any fixed finite number of distinct diagonal squares fits in each one for large M in the root progression. Thus repeated column types correspond to different, independently corruptible physical cells. The winning five fixed column words are 386425, 242925, 920450, 113775, 282900 (bit i for lower order i, bit i+10 for its rival). The replay checks an actual diagonal bank on each rail. The adaptive recurrence gives a tree by storing the first query whose two branches win, and the same interval argument supplies distinct cells on every path. This concerns raw designation of the scale's pentagon, not deciding which order was chosen or proving descent.

```js
const F=[[1,1,0],[21,11,102],[26,11,153],[27,22,51],[126,121,51],[156,121,357],[216,121,969],[336,121,2193],[16,11,51],[36,11,255]];
const D=242,U=(1<<20)-1, E=[[0,1],[0,2],[0,3],[1,4],[2,5],[3,6],[2,8],[3,9],[4,5],[5,6],[8,9],[1,4,9],[1,7,8],[3,6,9],[4,6,7]];
const mask=a=>a.reduce((s,i)=>s|1<<i,0), pop=x=>{let n=0;while(x){x&=x-1;n++;}return n;};
function cols(r){
 const F0=F.map(([a,b,d])=>[a,b,r===297?d:12*(a-b)-d]);let k=0,M0;
 for(;k<2*D;k++){M0=r+1536*k;if(F0.every(([a,b,d])=>(a*M0+d-b*r)%(1536*b)===0))break;}
 if(k===2*D)throw Error("CRT");
 const M=M0+D*1536*100000;
 const slots=new Map(), want=E.map(mask);
 for(let j=1;j<=30;j++)for(let i=0;i<10;i++){
 const [a,b,d]=F0[i], x=j*a*D/b;if(x>=31*D)continue;
 const start=j*d*D/b,end=start+j*12*D;
 if(!slots.has(x))slots.set(x,[]);slots.get(x).push([start,end,i]);
 }
 const by=Object.fromEntries(want.map(s=>[s,[]]));
 for(const [x,ss] of [...slots].sort((u,v)=>u[0]-v[0])){
  const Z=[...new Set(ss.flatMap(a=>a.slice(0,2)))].sort((u,v)=>u-v);
  for(let i=1;i<Z.length;i++){
   const lo=Z[i-1],hi=Z[i], P=Math.floor((x*M+lo)/D)+1;
   if(D*P>=x*M+hi)continue;
   const q=[0,12].map(g=>mask(F0.flatMap(([a,b,d],i)=>Math.floor(P/((a*M+d)/b+g))%2?[i]:[])));
   const s=q[0]^q[1];if(!(s in by))continue;
   const w=q[0]|q[1]<<10;
   if(!by[s].some(t=>t.w===w))by[s].push({w,x,lo,hi});
  }
 }
 return {M0, rows:want.map(x=>by[x])};
}
function fixed(Q,A){
 const B=U^A, out=[];
 for(let i=0;i<20;i++)if(A>>i&1)for(let j=0;j<20;j++)if(B>>j&1)out.push(mask(Q.flatMap((w,k)=>((w>>i)^(w>>j))&1?[k]:[])));
 let best=Infinity, chosen=0;for(let s=0;s<1<<Q.length;s++){let n=pop(s);if(n>=best)continue;
 if(out.every(v=>pop(v&s)>=3)){best=n;chosen=s;}}
 return [best,chosen];
}
function adaptive(Q,A,depth){
 const B=U^A,memo=new Map();
 function go(x,y,s,k){
  const z=x|y;if(!(z&A)||!(z&B))return true;if(!k)return false;
  const key=[x,y,s,k].join(":");if(memo.has(key))return memo.get(key);
  for(let i=0;i<Q.length;i++)if(s>>i&1){
   const m=Q[i],c=U^m,t=s^(1<<i);if(!(m&z)||!(c&z))continue;
   if(go(x&m,(y&m)|(x&c),t,k-1)&&go(x&c,(y&c)|(x&m),t,k-1)){memo.set(key,true);return true;}
  }
  memo.set(key,false);return false;
 }
 return go(U,0,(1<<Q.length)-1,depth);
}

function find(r){
 const M=(r===297?223017:148683)+D*1536*100000, FF=F.map(([a,b,d])=>[a,b,r===297?d:12*(a-b)-d]), P=[];
 for(const [a,b,d] of FF)for(let j=1;j<=31;j++)for(const g of [0,12]){
  const x=j*a*D/b, y=j*(d+b*g)*D/b;
  if(x*M+y<=31*D*M) P.push([x,y]);
 }
 P.push([0,0],[31*D,0]);P.sort((a,b)=>a[0]-b[0]||a[1]-b[1]);
 const splits=[55,109,203,242,391,484], votes=Object.fromEntries(splits.map(s=>[s,[]]));
 const types=new Map();
 for(let j=1;j<P.length;j++){
  const L=P[j-1],H=P[j],lo=Math.ceil((L[0]*M+L[1])/D),hi=Math.ceil((H[0]*M+H[1])/D);
  if(lo>=hi)continue;
  const s=[0,12].map(g=>mask(FF.flatMap(([a,b,d],i)=>Math.floor(lo/((a*M+d)/b+g))%2?[i]:[])));
  const mask20=s[0]|s[1]<<10,w=Math.floor(lo/M);
  if(!types.has(mask20))types.set(mask20,[]); types.get(mask20).push({w,L,H});
  for(const B of splits)if(s[0]===s[1]&&(s[0]===B||s[0]===(1023^B)))votes[B].push([L,H,hi-lo]);
 }

 return [...types].filter(([s])=>s&&s!==U);
}
const A=109|(109<<10),B=U^A, pairs=[];
for(let i=0;i<20;i++)if(A>>i&1)for(let j=0;j<20;j++)if(B>>j&1)pairs.push([i,j]);
function selection(rows,cap,wide){return rows.flatMap(([s,slots])=>{
 const t=slots.find(v=>v.w<=cap&&(!wide||v.L[0]<v.H[0]));return t?[[s,t]]:[];});}
function fixed(Q,depth){
 const cuts=pairs.map(([a,b])=>Q.flatMap(([s],i)=>((s>>a)^(s>>b))&1?[i]:[]));
 if(cuts.some(q=>q.length===0))return null;
 const cuts2=cuts.filter((q,i)=>!cuts.some((r,j)=>j!==i&&(r.length<q.length||r.length===q.length&&j<i)&&r.every(k=>q.includes(k)))).sort((a,b)=>a.length-b.length);
 const mem=new Set(), counts=Array(Q.length).fill(0),seq=[];
 function go(k){
  const missing=cuts2.map(xs=>[xs,3-xs.reduce((v,i)=>v+counts[i],0)]).filter(x=>x[1]>0);
  if(!missing.length)return seq.slice();
  if(!k||missing.some(x=>x[1]>k))return null;
  const key=seq.slice().sort((a,b)=>a-b).join();if(mem.has(key))return null;mem.add(key);
  let lb=0,set=new Set();
  for(const [x,n] of missing)if(!x.some(i=>set.has(i))){lb+=n;x.forEach(i=>set.add(i));}
  if(lb>k)return null;
  for(const i of missing[0][0]){
   if(counts[i]===3)continue;
   counts[i]++;seq.push(i);
   const ans=go(k-1);if(ans)return ans;
   seq.pop();counts[i]--;
  }
  return null;
 }
 const ans=go(depth);return ans?.map(i=>Q[i])??null;
}
function adaptive(Q,k){
 const mem=new Map();
 function go(x,y,d){
  const z=x|y;if(!(z&A)||!(z&B))return true;
  if(!d)return false;
  const key=[x,y,d].join();if(mem.has(key))return mem.get(key);mem.set(key,false);
  for(const [i,j] of pairs)if((z>>i&1)&&(z>>j&1)){
   const p=(x>>i&1)+(x>>j&1)+1;if(p>d||!Q.some(([s])=>((s>>i)^(s>>j))&1))return false;
  }
  for(const [m] of Q){
   const n=U^m;if(!(m&z)||!(n&z))continue;
   if(go(x&m,(y&m)|(x&n),d-1)&&go(x&n,(y&n)|(x&m),d-1)){mem.set(key,true);return true;}
  }
  return false;
 }
 return go(U,0,k);
}

for(const r of [297,1227]){
 const q=find(r), wr=(w)=>selection(q,w,true),all=(w)=>selection(q,w,false);
 const f=fixed(wr(10),5);
 if(!f||fixed(all(9),5)||adaptive(all(5),5)||!adaptive(wr(6),5)||adaptive(all(9),4)||!adaptive(wr(10),4))throw Error(r);
 const M=(r===297?223017:148683)+D*1536*100000;
 const ff=F.map(([a,b,d])=>[a,b,r===297?d:12*(a-b)-d]);
 console.log(r,f.map(([s,{L,H}])=>{
  const lo=L[0]*M+L[1],hi=H[0]*M+H[1];
  const k=Math.floor(Math.sqrt((lo+hi)/(2*D))),P=k*k;
  const vs=[0,12].map(g=>mask(ff.flatMap(([a,b,d],i)=>Number(BigInt(P)/(BigInt((a*M+d)/b)+BigInt(g))%2n)?[i]:[])));
  if((vs[0]|vs[1]<<10)!==s||P*D<lo||P*D>=hi||P>=11*M)throw Error("cell");
  return k;
 }));
}
```
