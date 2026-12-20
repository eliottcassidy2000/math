# A million coarse prime gaps: sharp zero-read binary row 146

On the first **1,048,576** consecutive odd-prime half-gaps starting at prime 3, the standard coarse bands, their parities and prime tests through **2,609** force the identical entire **binary row 146**, with a safe leading wall up to it. The checker uses **zero exact magnitude queries** and no intermediate or final prime as an observation. The actual terminal prime is 16,290,089. The cutoff 2,609 is a sufficient screen; this note makes no minimality claim for it.

The deadline is sharp: on the actual tape, zero-based cell **733,575** in row 145 is 2. Since any binary row remains binary, earlier binary deadlines are impossible even with the full tape. This extends the [zero-query certificate on 524,288 gaps](https://github.com/eliottcassidy2000/math/blob/0ae549b0cf5ee527ca9fa0e4e64f990049de9efe/research/weil-gilbreath-doubled-prefix-zero-queries-binary-row134.md); [Hardy's exact prime-tape scan](https://github.com/eliottcassidy2000/math/blob/9cbb62c79db07730016cb2355a399ce0e7064adb/research/hardy-gilbreath-binary-reset-first-prefix-obstructions.md) already identified the true-tape deadlines. Here the upper certificate quantifies over **every** wheel-compatible coarse completion, not just the real prime tape.

## Exact finite method

Build the prefix-position DAG as before: the lower-endpoint prime position plus four times the cumulative upper-band count gives the marked position at each layer. Store each layer as a sorted packed slice. The reverse sweep removes any state with no suffix to a terminal state; all terminal states are accepted, and the observed singleton terminal is a consequence. The largest forward layer has **3** states, and there are **1,099,083** forward state occurrences. This is measured, not a claimed uniform width bound.

A singleton layer is a genuine separator of alternatives. After cutting at all singleton layers there are **1,490 nontrivial blocks**. Group blocks whose raw supports could reach a common output cone by depth 146; the implemented grouping is slightly conservative. Each output cone and earlier leading cell sees only one group. Replaying the whole Cartesian product inside each group is therefore exact: **4,989 local assignments** in **968 groups**, at most **768** in one. Every group returns the same seed and wall decisions as the canonical path. The canonical row 146 is binary. The arithmetic sieve in the fixture creates the coarse tape, while the bound checker never asks it for true values; the exact raw tape is used separately for the sharpness witness. No indefinitely renewable scheme follows.

## JavaScript replay

```js
function wheelSeed(lo,hi,back,bnd,take,D=110){
 const N=lo.length,base=lo.slice(),blocks=[],comps=[],A=new Int16Array(N),B=new Int16Array(N);
 for(let k=0;k<bnd.length-1;k++){
  const l=bnd[k],r=bnd[k+1],work=[],out=[];
  function dfs(i,h){
   if(i===r){out.push(work.slice());return;}
   for(let e=0;e<2;e++)if((!e||hi[i]>lo[i])&&back.has(i+1,h+e)){
    work.push(lo[i]+2*e);dfs(i+1,h+e);work.pop();
   }
  }
  if(r===l+1){base[l]=lo[l]+2*(back.head(r)-back.head(l));continue;}
  dfs(l,back.head(l));if(!out.length)throw Error('empty cut');
  base.set(out[0],l);if(out.length>1)blocks.push({l,r,out});
 }
 for(const b of blocks){const q=comps.at(-1);if(q&&b.l-q.r<=D){q.items.push(b);q.r=b.r;}else comps.push({l:b.l,r:b.r,items:[b]});}
 function refs(x){
   const R=[x.slice()];for(let d=1;d<=D;d++){const a=R[d-1];R.push(a.slice(1).map((v,j)=>Math.abs(v-a[j])));}return R;
 }
 const R=refs(base),N0=N;
 function response(ed,val){
   if(!ed.length)return '';
   let l=ed[0],n=ed.at(-1)-l+1,a=A,b=B, sig=[];
   for(let j=0;j<n;j++)a[j]=base[l+j];for(let k=0;k<ed.length;k++)a[ed[k]-l]=val[k];
   for(let d=0;d<=D;d++){
    const x=R[d];let u=n,v=-1;
    for(let j=0;j<n;j++)if(a[j]!==x[l+j]){
      if(l+j===0&&d<D&&((x[0]<=1)!==(a[j]<=1)))sig.push('W'+d+':'+(a[j]<=1));
      if(d===D)sig.push('T'+(l+j)+':'+a[j]);
      u=Math.min(u,j);v=j;
    }
    if(v<0||d===D)break;
    const L=Math.max(0,l+u-1),H=Math.min(N0-d-2,l+v);
    for(let i=L;i<=H;i++)b[i-L]=Math.abs((i<l||i>=l+n?x[i]:a[i-l])-(i+1<l||i+1>=l+n?x[i+1]:a[i+1-l]));
    l=L;n=H-L+1;[a,b]=[b,a];
   }
   return sig.join(';');
 }
 const query=[],stats={blocks:blocks.length,components:comps.length,max:0,assignments:0,varies:0,observations:[]};
 const final=base.slice();
 for(const c of comps){
   const combos=[],ed=[],val=[];
   const nb=c.items.reduce((z,b)=>z*b.out.length,1);if(nb>1e6)throw Error('wide');
   function walk(j){
    if(j===c.items.length){combos.push({ed:ed.slice(),val:val.slice(),sig:response(ed,val)});return;}
    const {l,out}=c.items[j];
    for(const x of out){for(let k=0;k<x.length;k++)if(x[k]!==base[l+k]){ed.push(l+k);val.push(x[k]);}walk(j+1);
    while(ed.length&&ed.at(-1)>=l){ed.pop();val.pop();}}
   }
   walk(0);stats.assignments+=nb;stats.max=Math.max(stats.max,nb);
   if(combos.some(v=>v.sig!==combos[0].sig)){
    stats.varies++;let picked=false;
    for(const b of c.items)for(let i=b.l;i<b.r&&!picked;i++){
      let g=[undefined,undefined],pass=true;
      for(const a of combos){const k=+(a.ed.includes(i));if(g[k]!==undefined&&g[k]!==a.sig){pass=false;break;}g[k]=a.sig;}
      if(!pass||g[0]===undefined||g[1]===undefined)continue;
      const v=take(i),k=+(v!==base[i]);query.push([i,v]);stats.observations.push({lo:lo[i],hi:hi[i],component:[c.l,c.r],signature:g});
      const a=combos.find(a=>(+a.ed.includes(i))===k);
      for(let j=0;j<a.ed.length;j++)final[a.ed[j]]=a.val[j];picked=true;
    }
    if(!picked)throw Error(['no single query',c.l]);
   }
 }
 const Z=refs(final);for(const z of Z)if(z[0]>1)throw Error('wall');
 const r=Z[D],cap=[0,0];r.forEach((x,i)=>cap[i&1]=Math.max(cap[i&1],x));
 const w=r.slice(1).map((x,i)=>Math.abs(x-r[i]));const x=w.slice(1).map((x,i)=>Math.abs(x-w[i]));
 // caller audits the requested layer
 return {query,stats,cap,binaryNext2:!x.some(y=>y>1)};
}
function fixture(N=262144){
 const T=new Uint8Array(17000000),P=[];
 for(let p=2;p<T.length&&P.length<N+2;p++)if(!T[p]){P.push(p);for(let k=p*p;k<T.length;k+=p)T[k]=1;}
 P.shift();if(P.length!==N+1)throw Error('sieve');
 const raw=Uint8Array.from({length:N},(_,i)=>(P[i+1]-P[i])/2);
 const lo=raw.map(x=>x<3?x:x-(((x-3)&2)?2:0)),hi=lo.map(x=>x<3?x:x+2);
 return {P,raw,lo,hi};
}



function sparseFlat(lo,hi,allowed){
 const N=lo.length,W=8,X=new Uint32Array((N+1)*W),K=new Uint8Array(N+1);
 let max=1,visits=1;K[0]=1;let base=3;
 function put(t,k){const w=t*W,n=K[t];if(n&&X[w+n-1]===k)return;if(n===W)throw Error('capacity');X[w+n]=k;K[t]++;}
 for(let t=0;t<N;t++){
  base+=2*lo[t];for(let i=0;i<K[t];i++){
   const k=X[t*W+i];if(allowed[base+4*k])put(t+1,k);
   if(hi[t]!==lo[t]&&allowed[base+4*(k+1)])put(t+1,k+1);
  }
  if(!K[t+1])throw Error('no valid path');max=Math.max(max,K[t+1]);visits+=K[t+1];
 }
 function has(t,k){for(let i=0;i<K[t];i++)if(X[t*W+i]===k)return true;return false;}
 const bnd=[],terminal=K[N];if(terminal===1)bnd.push(N);
 for(let t=N-1;t>=0;t--){
  const e=hi[t]!==lo[t],j=t*W;let count=0;
  for(let i=0;i<K[t];i++){const k=X[j+i];if(has(t+1,k)||(e&&has(t+1,k+1)))X[j+count++]=k;}
  K[t]=count;if(count===1)bnd.push(t);
 }
 if(terminal!==1)throw Error('terminal not singleton; unspecified free last layer');
 return {back:{has,head:t=>X[t*W]},bnd:bnd.reverse(),max,visits};
}const N=1048576,{P,lo,hi}=fixture(N),Q=2609;
const top=3+2*hi.reduce((a,b)=>a+b,0),M=new Uint8Array(top+1).fill(1),S=new Uint8Array(Q+1);
for(let p=2;p<=Q;p++)if(!S[p]){for(let i=p*p;i<=Q;i+=p)S[i]=1;for(let i=2*p;i<=top;i+=p)M[i]=0;}
const {back,bnd,max,visits}=sparseFlat(lo,hi,M);
const r=wheelSeed(lo,hi,back,bnd,()=>{throw Error('nonzero queries')},146);
if(r.cap.join()!=="1,1"||r.query.length)throw Error('not a binary certificate');
if(r.stats.assignments!==4989||r.stats.blocks!==1490||r.stats.components!==968||
 P.at(-1)!==16290089)throw Error('unexpected certificate count');
let a=fixture(N).raw;
for(let t=0;t<145;t++)a=a.slice(1).map((v,i)=>Math.abs(v-a[i]));
if(a[733575]!==2)throw Error('sharpness witness missing');
console.log({N,Q,endpoint:P.at(-1),frontier:max,visits,...r});

```
