# Zero-read certification of the full Gilbreath row-110 seed

**Finite theorem.** On the first 262,144 consecutive-odd-prime half-gaps, give only the usual bands (1 and 2 singleton; afterwards bands of width four split by parity), and the initial prime 3. The complete wheel of all test primes up through **1,223** certifies the exact common row 110, the earlier leading wall and a fully binary row 112. The verifier makes **zero exact magnitude queries** and receives neither the endpoint nor any intermediate prime positions. Alternate paths are only wheel-admissible, not assumed prime or consecutive.

The cutoff 1,223 is **sharp for an initial segment of test primes with no magnitude queries**, not for the number of primes in an arbitrary panel. With tests only through 1,222, replace the true half-gap pair (5,3) at zero-based sites 224,658 and 224,659 by (3,5). The true local prime positions are (3,117,421; 3,117,431; 3,117,437); the sole altered position is 3,117,427 = 1,223 × 2,549. It passes every smaller test and keeps the endpoint and all bands and parities. But row-110 position 224,643 changes from 0 to 6. At cutoff 1,021 a single exact query suffices, and at least one is necessary: the same witness supplies necessity. The zero-read theorem is not a renewal theorem.

## Proof of the computation

The [prefix-position wheel](https://github.com/eliottcassidy2000/math/blob/e83a18ddb1dc84b61c150000f76bcb3f9fc60d10/research/weil-gilbreath-row110-wheel-prefix-2497-online-reads.md) is a finite DAG. Its state is the cumulative count of upper band choices, index is the number of raw gaps traversed, and its physical position is the lower-endpoint prefix from 3 plus four times the state. Eliminate states unreachable from the root or without a suffix to any terminal state. Cut at every layer with only one surviving state. Choices between the cuts concatenate freely because their boundary states agree. At 1,223 there are **483 nontrivial blocks**. In particular, no terminal position has to be provided.

A raw block influences a row-d output only if an index in the block lies in that output's length-(d+1) cone. Merge consecutive variable blocks into components when their raw separation could permit interaction by depth 110; the implemented condition is slightly conservative. Each output or earlier wall cell sees at most one component; the rest of its cone is fixed. Thus one need not enumerate the Cartesian product across these components. Pick the lexicographically first local path in every block as a canonical reference. Within each component enumerate all combinations and compute the changed values, leaving other components canonical. At 1,223 this takes **1,233 component replays**, at most **64** in one component. All components give the same row-110 values and earlier wall decisions as the canonical choice. Check the canonical row-110 lane caps (2,1) and its next two folds directly.

This uses the linked-path insight of the [746-read certificate](https://github.com/eliottcassidy2000/math/blob/9b14f62314dc1f5d9d8345a74ff2c84ab09eb14e/research/weil-gilbreath-row110-correlated-wheel-746-online-reads.md) and differs from examining one [primitive excursion](https://github.com/eliottcassidy2000/math/blob/c5a3c8d35a9969fc98d2afc50a2204879dcb895f/research/erdos-gilbreath-row110-all-primitive-wheel-excursions-mod3-5.md) at a time: any number of alternatives can coexist within a component. For cutoff 1,021 the analogous scan has 868 nontrivial blocks, 471 components and 4,350 component replays. It finds exactly one component with different signatures, and the value of gap 224,658 alone separates those signatures. The query choice is made before it is answered.

## Replay (JavaScript)

```js
function sparse(lo,hi,allowed,first=3,last=null){
 const n=lo.length,L=[Int32Array.of(0)];let base=first,most=1,visits=1;
 for(let t=0;t<n;t++){
   base+=2*lo[t];const u=hi[t]!==lo[t],old=L[t],cand=[];
   for(let r of old){
      if(cand.at(-1)!==r&&allowed[base+4*r])cand.push(r);
      if(u&&allowed[base+4*(r+1)])cand.push(r+1);
   }
   L.push(Int32Array.from(cand));most=Math.max(most,cand.length);visits+=cand.length;
   if(cand.length===0||visits>12000000)throw Error(['frontier',t,cand.length,visits]);
 }
 let back=new Array(n+1),bnd=[];let live=new Set(last===null?L[n]:[(last-base)/4]),force=0,ambiguity=0,pairs=0;
 back[n]=Int32Array.from(live);if(live.size===1)bnd.push(n);if(live.size===1&&!L[n].includes([...live][0]))throw Error('endpoint unreach');
 for(let t=n-1;t>=0;t--){
   const next=new Set, u=hi[t]>lo[t];let a=false,b=false;
   for(const k of L[t]){if(live.has(k)){a=true;next.add(k);}if(u&&live.has(k+1)){b=true;next.add(k);}}
   if(u&&(!a||!b)){force++;if(a)hi[t]=lo[t];else if(b)lo[t]=hi[t];else throw Error('no transition');}
   if(a&&b)ambiguity++;
   live=next;back[t]=Int32Array.from(live);if(live.size===1)bnd.push(t);
 }
 return {force,ambiguity,most,visits,lastStates:L[n].length,bnd:bnd.reverse(),back};
}
function wheelSeed(lo,hi,back,bnd,take,D=110){
 const N=lo.length,base=lo.slice(),blocks=[],comps=[],A=new Int16Array(N),B=new Int16Array(N);
 for(let k=0;k<bnd.length-1;k++){
  const l=bnd[k],r=bnd[k+1],work=[],out=[];
  function dfs(i,h){
   if(i===r){out.push(work.slice());return;}
   for(let e=0;e<2;e++)if((!e||hi[i]>lo[i])&&back[i+1].includes(h+e)){
    work.push(lo[i]+2*e);dfs(i+1,h+e);work.pop();
   }
  }
  dfs(l,back[l][0]);if(!out.length)throw Error('empty cut');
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
 if(x.some(y=>y>1)||cap.join()!=="2,1")throw Error('audit');
 return {query,stats,cap,reset:D+2};
}
function fixture(N=262144){
 const T=new Uint8Array(3700000),P=[];
 for(let p=2;p<T.length&&P.length<N+2;p++)if(!T[p]){P.push(p);for(let k=p*p;k<T.length;k+=p)T[k]=1;}
 P.shift();if(P.at(-1)!==3681151)throw Error('sieve');
 const raw=Uint8Array.from({length:N},(_,i)=>(P[i+1]-P[i])/2);
 const lo=raw.map(x=>x<3?x:x-(((x-3)&2)?2:0)),hi=lo.map(x=>x<3?x:x+2);
 return {P,raw,lo,hi};
}

const {raw,lo,hi,P}=fixture();  // raw and P below this line are used only for the sharpness witness.
function wheel(Q,top){const M=new Uint8Array(top+1).fill(1),S=new Uint8Array(Q+1);
 for(let p=2;p<=Q;p++)if(!S[p]){for(let i=p*p;i<=Q;i+=p)S[i]=1;for(let i=2*p;i<=top;i+=p)M[i]=0;}return M;
}
const top=3+2*hi.reduce((a,b)=>a+b,0),W=wheel(1223,top),{back,bnd}=sparse(lo.slice(),hi.slice(),W);
const r=wheelSeed(lo,hi,back,bnd,()=>{throw Error("nonzero reads");});
if(r.query.length||r.stats.blocks!==483||r.stats.assignments!==1233||r.stats.max!==64||
   r.stats.varies||r.reset!==112||r.cap.join()!=="2,1")throw Error(JSON.stringify(r));
const p=224658,b=raw.slice();[b[p],b[p+1]]=[3,5];
if(P[p]!==3117421||P[p+2]!==3117437||raw[p]!==5||raw[p+1]!==3||
   !wheel(1222,3117427)[3117427]||W[3117427])throw Error("arithmetic witness");
let a=raw.slice(),z=b;const fold=x=>x.slice(1).map((v,i)=>Math.abs(v-x[i]));
for(let d=0;d<110;d++){a=fold(a);z=fold(z);}
if(a[224643]!==0||z[224643]!==6)throw Error("seed witness");
console.log(r);
```
