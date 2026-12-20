# One new prime fixes the doubled prefix four rows before the first binary row

On the first **524,288 half-gaps**, ending at 7,754,113, the coarse band/parity data and starting prime 3 already certify the first possible common binary row, **134**, with the [original 18-test panel](https://github.com/eliottcassidy2000/math/blob/dedc6b432106886b5cd396e678736d968ec0ecdb/research/erdos-gilbreath-row110-zero-queries-all-wheel-excursions.md). [Shannon independently reaches that binary deadline with just nine tests](https://github.com/eliottcassidy2000/math/blob/72e13fafadbc56af496aebe139267324c7b8b843/research/shannon-gilbreath-same-nine-prime-wheel-doubles-prefix-binary-134.md).

This note asks for earlier **integer coalescence**, not early binary height. Add just **613** to the 18-test panel: all allowed tapes now agree at **row 130**, which still contains entries above one. The replay certifies the leading wall and the binary row at 134 without any magnitude or endpoint reads. This is the smallest new prime that can achieve row 130 with the stated starting panel. It is not a claim of minimum total panel size for this new target.

## The one-test obstruction

The consecutive prime positions are 7,621,421; 7,621,433; 7,621,463. Their raw half-gaps (6,15) may be replaced by (4,17) within the same bands and parities. The proposed midpoint becomes **7,621,429 = 613 × 12,433**, while every other position is unchanged. Both factors are prime, and neither is in the original panel. This is a genuine wheel-compatible alternative, not a consecutive-prime alternative. It changes row-130 site 515,906 from 2 to 0 and site 515,908 from 3 to 1. It still changes site 515,908 from 2 to 0 at row 132. Yet its discrepancy dies at row 134. No extra prime below 613 can separate this pair, and a stronger proof of the old wheel cannot make row 130 unique.

## Blind verification of the sufficient test

Generate the band lower endpoints as a fixture, then discard the underlying values. Choose a reference using only the band path graph and divisibility tests. Enumerate primitive excursions relative to the reference and merge histories only when they agree on the future cone and its adjoining parent, as in the [nine/ten-prime frontier proof](https://github.com/eliottcassidy2000/math/blob/ac535e81456b19e2d963a874053aa06454b6bddd/research/erdos-gilbreath-row110-nine-ten-prime-pareto-certificate.md). The 19-test check has 27,398 primitive candidates in 12,349 separable groups, makes 53,764 representative replays, and every choice has the common row 130 and safe wall. All compatible selections are included. This is a second finite checkpoint, not an infinite renewal law.

```js

const N=524288,D=130,F=new Uint8Array(8000001),p=[];
for(let v=2;v<F.length&&p.length<N+2;v++)if(!F[v]){p.push(v);for(let z=v*v;z<F.length;z+=v)F[z]=1;}
const low=Uint8Array.from({length:N},(_,i)=>{const x=(p[i+2]-p[i+1])/2;return x<3?x:3+4*Math.floor((x-3)/4)+((x-3)&1);});
function wheelPath(bands,Q){
 let cur=[3],layers=[],maxWidth=1;
 for(const l of bands){
  const next=new Map();
  for(const a of cur)for(const b of l<3?[l]:[l,l+2]){
   const z=a+2*b;
   if(Q.every(q=>z===q||z%q)&&!next.has(z))next.set(z,a);
  }
  if(!next.size)throw Error("no path");
  layers.push(Int32Array.from([...next].flat()));cur=[...next.keys()];maxWidth=Math.max(maxWidth,cur.length);
 }
 let z=cur[0];const r=new Int32Array(bands.length+2);r[0]=2;r[r.length-1]=z;
 for(let i=bands.length-1;i>=0;i--){
  const q=layers[i];let k=0;while(q[k]!==z)k+=2;
  z=q[k+1];r[i+1]=z;
 }
 return {r,maxWidth};
}

function certify(low,Q){
 const N=low.length,D=130,nom=wheelPath(low,Q),p=nom.r;
const R=[Uint8Array.from({length:N},(_,i)=>(p[i+2]-p[i+1])/2)];
for(let t=1;t<=D;t++){let a=R[t-1];R.push(Uint8Array.from({length:a.length-1},(_,i)=>Math.abs(a[i]-a[i+1])));}

const delta=x=>x<3?0:((Math.floor((x-3)/2)&1)?-2:2),d=Int8Array.from(R[0],delta);

let active=[],maxActive=0,maxShift=0,maxSpan=0,closed=0;
const counts={},pieces=[];
function allowed(i,H){const v=p[i+2]+4*H;return Q.every(q=>v===q||v%q);}
for(let i=0;i<N;i++){
 const next=[],s=d[i]/2;
 for(const {H,edits} of active){
  if(allowed(i,H))next.push({H,edits});
  if(s){
   const k=H+s;
   if(k&&allowed(i,k))next.push({H:k,edits});
   if(k&&allowed(i,k))next.at(-1).edits=[...edits,i];
   if(!k){
    const n=edits.length+1;counts[n]=(counts[n]??0)+1;maxSpan=Math.max(maxSpan,i-edits[0]);closed++;
    pieces.push([...edits,i]);
   }
  }
 }
 if(s&&allowed(i,s))next.push({H:s,edits:[i]});
 active=next;maxActive=Math.max(maxActive,active.length);for(const r of active)maxShift=Math.max(maxShift,Math.abs(r.H));
 if(active.length>200000)throw Error("too many");
}


pieces.sort((a,b)=>a[0]-b[0]||a.at(-1)-b.at(-1));
let ways=1n,groups=0,total=0,maxOpts=0,maxGroup=0,maxLife=0,which=null,stats={},fail=null,failType=null;
function replay(edits){
 let a=edits[0],b=edits.at(-1),right=b+2;
 const trace=[];
 const encode=(t,z,val)=>t*2**28+(z+t+1)*256+val;
 const v=new Int16Array(D+b-a+2),w=v.slice();
 v.set(R[0].subarray(a,b+1));for(const j of edits){v[j-a]+=d[j];trace.push(encode(0,j,v[j-a]));}
 for(let t=1;t<=D;t++){
  const L=Math.max(0,a-1),U=Math.min(b,N-t-1),A=R[t-1],B=R[t];let l=U+1,r=L-1;
  for(let z=L;z<=U;z++){
   const x=z>=a?v[z-a]:A[z],y=z+1<=b?v[z+1-a]:A[z+1],q=Math.abs(x-y);
   w[z-L]=q;if(q!==B[z]){trace.push(encode(t,z,q));if(l>U)l=z;r=z;if(z===0&&q>1){failType=["wall",t,q];return null;}}
  }
  if(r<l){maxLife=Math.max(maxLife,t);return {right,trace};}
  right=Math.max(right,r+t+2);v.set(w.subarray(l-L,r-L+1));a=l;b=r;
 }
 failType=["seed",a,b,[...v.subarray(0,b-a+1)]];
 return null;
}

let maxStates=0, expansions=0;
function addr(x){return Math.floor((x%(2**28))/256);}
for(let k=0;k<pieces.length;){
 let opts=[{edits:[],trace:[],count:1n}],j=k,bar=pieces[k][0]+1;
 while(j<pieces.length&&pieces[j][0]<bar){
  const q=pieces[j++],old=opts.length;
  for(let r=0;r<old;r++){
   const u=opts[r];if(u.edits.length&&u.edits.at(-1)>=q[0])continue;
   const v=u.edits.concat(q),patch=replay(v);expansions++;
   if(patch===null){fail=v;break;}
   opts.push({edits:v,trace:patch.trace,count:u.count});bar=Math.max(bar,patch.right);
  }
  if(fail)break;
  const p=pieces[j]?.[0]??N;
  const map=new Map;
  for(const o of opts){
   const last=o.edits.at(-1)??-1;
   o.trace=o.trace.filter(x=>addr(x)>=p);
   const key=(last>=p?last:-1)+";"+o.trace.join(",");
   const prev=map.get(key);if(prev)prev.count+=o.count;else map.set(key,o);
  }
  opts=[...map.values()];maxStates=Math.max(maxStates,opts.length);
  if(opts.length>10000){failType=["oversize",k,j,bar];break;}
 }
 if(fail||failType)break;
 const width=j-k;stats[width]=(stats[width]??0)+1;
 const mass=opts.reduce((s,o)=>s+o.count,0n);
 maxGroup=Math.max(maxGroup,width);
 ways*=mass;groups++;k=j;
}
 
 if(fail||failType||active.length){
  let moved=[];
  if(fail){let shift=0;for(let i=fail[0];i<=fail.at(-1);i++){
   if(fail.includes(i))shift+=2*d[i];if(shift)moved.push(p[i+2]+shift);
  }}
  const factor=x=>{let f=[];for(let q=2;q*q<=x;q++)if(x%q===0){f.push(q);while(x%q===0)x/=q;}if(x>1)f.push(x);return f;};
  return {fail,failType,open:active.length,groups,seen:pieces.length,cause:moved.map(x=>[x,factor(x)])};
 }
 if(R.some(a=>a[0]>1))throw Error("wall");
 let C=R[D];for(let j=0;j<4;j++){C=C.slice(1).map((v,i)=>Math.abs(v-C[i]));if(C[0]>1)throw Error("wall after seed");}
 if(C.some(x=>x>1))throw Error("reset");
 return {N,closed,groups,maxGroup,maxLife,maxWidth:nom.maxWidth,last:p.at(-1),bits:ways.toString(2).length,maxStates,expansions,seed:R[D],path:p};
}

const q=[3,5,7,11,13,17,19,23,29,31,37,41,43,47,67,71,613,761,1223],v=certify(low,q);
if(v.N!==524288||v.closed!==27398||v.groups!==12349||v.maxLife!==130||v.last!==7754113||v.maxStates!==96||v.expansions!==53764)throw Error(JSON.stringify(v));
const i=515912,Z=Uint8Array.from({length:N},(_,j)=>(p[j+2]-p[j+1])/2),W=Z.slice();
if(Z[i]!==6||Z[i+1]!==15||p[i+1]!==7621421||p[i+2]!==7621433||p[i+3]!==7621463)throw Error("witness");
W[i]=4;W[i+1]=17;if(p[i+1]+8!==613*12433)throw Error("factorization");
for(const r of [613,12433])for(let a=2;a*a<=r;a++)if(r%a===0)throw Error("factor not prime");
for(let t=0;t<134;t++){
 if(t===130&&(Z[515906]!==2||W[515906]!==0||Z[515908]!==3||W[515908]!==1))throw Error("separation");
 if(t===132&&(Z[515908]!==2||W[515908]!==0))throw Error("seed separation");
 for(let j=0;j<N-t-1;j++){Z[j]=Math.abs(Z[j]-Z[j+1]);W[j]=Math.abs(W[j]-W[j+1]);}
}
if(W.subarray(0,N-134).some((x,i)=>x!==Z[i]))throw Error("coalescence");
console.log(v.closed,v.groups,v.bits,v.expansions);
```
