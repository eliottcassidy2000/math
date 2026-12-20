# Doubling the coarse prefix: a sharp binary row 134 with zero gap reads

Extend the [262,144-gap zero-query certificate](https://github.com/eliottcassidy2000/math/blob/301831adc1d5fa518021902a8d57bb7aa3936966/research/weil-gilbreath-row110-zero-queries-sharp-wheel-1223.md) to **524,288** consecutive odd-prime half-gaps. Only standard bands, parities, the starting prime 3 and named divisibility tests are supplied. No exact magnitude is read, no endpoint or checkpoint prime is furnished, and there is no assumption that alternate paths are consecutive primes. The observed prefix ends at 7,754,113.

| Task | Prime tests | Result |
|---|---|---|
| Exact row 110 | All primes through **2,089** | Exact cap pair (13,8); the old cap-two seed does not persist. |
| Exact binary row | All primes through **1,597** | All linked completions give the identical **binary row 134**, and preserve the earlier leading wall. |

**The distinctions are sharp.** In the first line, replacing the actual gaps (3,6) by (5,4) at zero-based positions 405,705 and 405,706 moves the intermediate candidate to 5,888,891 = 2,089 × 2,819 and changes cell 405,701 of row 110 from 7 to 5. Since the changed candidate passes every test below 2,089, that wheel ceiling is sharp for exact row 110. Both replacement heights are in the original bands; the next position is restored. In the second line, the *actual* tape has value 2 at zero-based row-133 cells 515,907 and 515,908. A binary row remains binary, so 134 is the earliest possible universal binary deadline on this prefix. No minimal prime panel or prime ceiling is claimed for row 134.

Use the same exact component method as before: cut the reachable-and-co-reachable position DAG at singleton layers; concatenate arbitrary block choices; merge blocks that can influence a common cone up to the specified depth. Replay every joint selection inside each component from one canonical tape. Different components cannot contribute to the same cone. The row-110 run uses **820** local assignments across **295** components; the row-134 run uses **6,142** assignments across **692** components. The common wall checks are part of both replays. The test on the doubled prefix establishes a finite extension, not an indefinite recurrence.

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
 // caller audits the requested layer
 return {query,stats,cap,binaryNext2:!x.some(y=>y>1)};
}
function fixture(N=262144){
 const T=new Uint8Array(8000000),P=[];
 for(let p=2;p<T.length&&P.length<N+2;p++)if(!T[p]){P.push(p);for(let k=p*p;k<T.length;k+=p)T[k]=1;}
 P.shift();if(P.length!==N+1)throw Error('sieve');
 const raw=Uint8Array.from({length:N},(_,i)=>(P[i+1]-P[i])/2);
 const lo=raw.map(x=>x<3?x:x-(((x-3)&2)?2:0)),hi=lo.map(x=>x<3?x:x+2);
 return {P,raw,lo,hi};
}



const N=524288,{P,raw,lo,hi}=fixture(N);
const top=3+2*hi.reduce((a,b)=>a+b,0);
function run(Q,D){
 const M=new Uint8Array(top+1).fill(1),S=new Uint8Array(Q+1);
 for(let p=2;p<=Q;p++)if(!S[p]){for(let x=p*p;x<=Q;x+=p)S[x]=1;for(let x=2*p;x<=top;x+=p)M[x]=0;}
 const {back,bnd}=sparse(lo.slice(),hi.slice(),M);
 return wheelSeed(lo,hi,back,bnd,()=>{throw Error('nonzero queries')},D);
}
const early=run(2089,110),late=run(1597,134);
if(P.at(-1)!==7754113||early.query.length||late.query.length||
 early.cap.join()!=="13,8"||early.stats.assignments!==820||
 late.cap.join()!=="1,1"||late.stats.assignments!==6142)throw Error('certification');
// Sharpness witnesses are the only audit below that uses exact reference heights.
let a=raw.slice(),b=a.slice();b[405705]=5;b[405706]=4;
if(raw[405705]!==3||raw[405706]!==6||
   P[405705]+2*b[405705]!==2089*2819)throw Error("invalid witness");
for(let t=1;t<=133;t++){
 a=a.slice(1).map((v,i)=>Math.abs(v-a[i]));
 if(t<=110)b=b.slice(1).map((v,i)=>Math.abs(v-b[i]));
 if(t===110&&(a[405701]!==7||b[405701]!==5))throw Error("missing row-110 witness");
}
if(a[515907]!==2||a[515908]!==2)throw Error("missing row-133 witness");
console.log({early,late});
```
