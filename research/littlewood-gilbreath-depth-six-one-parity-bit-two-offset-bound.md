# Depth six needs only one row parity for a two-offset prime bound

**Theorem.** Suppose the half-gaps of actual consecutive primes greater than 5 lie in the two bands {B,B+1,B+2}, {B+H,B+H+1,B+H+2}, with B≥1 and H≥20. A run of sixth absolute-difference cells that are all greater than 10 and have one fixed parity has length O((log(2+B+H))²). No fixed residue mod 4 is assumed. With a Cramér-scale gap bound on [X,2X], this subclass has run length O((log log X)²). The band and parity hypotheses are not derived from a Gilbreath wall obstruction.

Use the [symbolic 6⁷-window reduction and mod-15 wheel](https://github.com/eliottcassidy2000/math/blob/6e81b3c926f19a8a60892b0b9f33c683aaf7f38a/research/littlewood-gilbreath-depth-six-constant-potential-phase.md). The only change is that the output offset needs fixed parity rather than fixed mod-4 class. The split by offset parity is equivalent to split by output parity at fixed H. All actual hot windows are in the enlarged graph. In this enlargement one discards the numeric cutoff after requiring slope one, so it also covers the boundary case H=20.

There are 450 phase graphs and 40,520 cyclic components. Any path visits at most two cyclic components and 37 acyclic vertices. Of the cyclic components, 7,372 branch. For **all** of those, both edge weights (upper-band bit and within-band offset) are common cycle means plus a state potential. Their time periods are 8,16,24,40 with respective counts 6,924,224,172,52. In 7,312 of the 7,372 branching components one phase has a single value of the pair potential, giving an ordinary prime progression. In the remaining **60**, no phase is constant for both coordinates, but one phase has exactly **two** possible pair values.

For a fixed sampled phase of period T, passing to the prime positions turns the potential pair into at most two accumulated offsets from a fixed stride S=2T(B+Hμ+ν), where μ,ν are the common cycle means. This S is integral: each discrepancy time t has tμ and tν integral, and T is the gcd of those times. A simple component gives a one-offset progression. Any long run has a positive fraction of its length in a single component and loses at most a bounded factor when sampling. Apply the [same-index CRT sieve](https://github.com/eliottcassidy2000/math/blob/9878f0ac45f55f514328e21c72c58979c74d96bf/research/littlewood-gilbreath-finite-drift-palette-prime-wall.md) with two offsets. If the run is long enough for the bound to matter, at most two initial marked primes can equal selected sieving primes, so discard the first such marks or apply the argument to a third of the interval avoiding them. Explicitly, a dead residue is congruent to a composite candidate unless the candidate equals an assigned sieving prime; each assigned prime can appear at most once because the prime marks increase. Hence at most two dead indices can be exceptional, giving length at most 3Q−1 for product Q. The selected primes not dividing S have size O(log(2S)). As S=O(B+H), this proves the theorem uniformly, without assuming the prime marks are large compared with the band endpoints.

The one-parity bit is genuinely doing work in the potential method. The [two exact hot wheel loops without any residue mark](https://github.com/eliottcassidy2000/math/blob/80ae10a46ffd3aee44215b18ec4dc2604b2d04d5/research/littlewood-gilbreath-depth-six-wheel-hot-drift-counterexample.md) have distinct cycle means through the same state. They defeat any bounded cumulative palette for that coarser model, but are not actual prime runs. The result here does not assert that the 60 two-offset components force a quadratic logarithm, only that two offsets suffice.

## Exact replay

This uses a 15-bit word mask to enforce all wheel address checks: prepend one gap by shifting the allowed-start mask of the suffix back by the gap, then intersect with the unit mask. Tarjan's graph decomposition and the integral root-path discrepancy test are applied to every phase.

```js
function scan(D=6, Q=15, cap=15){
const K=6,L=K**D,J=L*Q,T=K*L,firstDiv=L/K;
const pat=Array.from({length:4},()=>[]),w=new Int8Array(D+1);
for(let i=0;i<T;i++){
 let j=i;for(let a=D;a>=0;a--){w[a]=j%6;j=(j/6)|0;}
 const orig=w.slice();
 // binary output, separately from the noisy coordinates
 const z=orig.map(x=>+(x>=3));for(let k=D;k>0;k--)for(let a=0;a<k;a++)z[a]^=z[a+1];
 if(!z[0])continue;
 const v=Int16Array.from(orig,x=>x%3+100*(x>=3));
 for(let k=D;k>0;k--)for(let a=0;a<k;a++)v[a]=Math.abs(v[a+1]-v[a]);
 pat[v[0]%2].push(i);
}
const good=Array.from({length:Q},(_,i)=>i%3&&i%5?1:0);
const head=new Int32Array(J).fill(-1),pre=new Int32Array(J).fill(-1),low=new Int32Array(J),id=new Int32Array(J).fill(-1),seen=new Uint8Array(J);const digits=new Uint8Array(D+1);
let masks;const acc={scc:0,cyc:0,branch:0,lengths:{},T:{},phase:{},bad:[],example:{},acy:0,visit:0};const gcd=(a,b)=>b?gcd(b,a%b):Math.abs(a);
for(let b=0;b<cap;b++)for(let h=0;h<Q;h++)for(let rr=0;rr<2;rr++){
 const ds=Array.from({length:6},(_,x)=>2*(b+(x>=3)*h+x%3)%Q),nx=[],arc=[],live=[];
 const mark=x=>{if(!seen[x]){seen[x]=1;live.push(x);}};
 if(rr===0){
  const M=good.reduce((a,x,j)=>a|(x<<j),0);
  let a=new Uint16Array([M]);
  for(let j=0;j<=D;j++){
   const n=a.length,b=new Uint16Array(n*6);
   for(let x=0;x<6;x++){const s=ds[x];for(let i=0;i<n;i++){const m=a[i];b[x*n+i]=M&((m>>>s)|(m<<(Q-s)));}}
   a=b;
  }
  masks=a;
 }
 for(const i of pat[rr]){
  const f=(i/6|0)*Q,t=(i%L)*Q, delta=ds[Math.floor(i/L)];
  for(let m=masks[i];m;m&=m-1){
   const r=31-Math.clz32(m&-m),u=f+r, x=t+(r+delta)%Q;
   mark(u);mark(x);nx.push(head[u]);head[u]=arc.length;arc.push(x);
  }
 }
 let time=0,st=[],C=[];
 function dfs(v){low[v]=pre[v]=time++;st.push(v);for(let j=head[v];j>=0;j=nx[j]){
  const u=arc[j];if(pre[u]<0){dfs(u);low[v]=Math.min(low[v],low[u]);}else if(id[u]<0)low[v]=Math.min(low[v],pre[u]);
 }if(low[v]===pre[v]){const l=[];let u;do{u=st.pop();id[u]=C.length;l.push(u);}while(u!==v);C.push(l);}}
 for(const u of live)if(pre[u]<0)dfs(u);
 acc.scc+=C.length;
 const cyc=new Int32Array(C.length),acy=new Int32Array(C.length);
 for(let i=0;i<C.length;i++){
  const list=C[i];let edges=0;for(const u of list)for(let j=head[u];j>=0;j=nx[j]){
   const q=id[arc[j]];if(q===i){edges++;continue;}cyc[i]=Math.max(cyc[i],cyc[q]);acy[i]=Math.max(acy[i],acy[q]);
  }
  if(!edges){acy[i]++;acc.acy=Math.max(acc.acy,acy[i]);continue;}
  cyc[i]++;acc.cyc++;acc.visit=Math.max(acc.visit,cyc[i]);acc.acy=Math.max(acc.acy,acy[i]);const bran=edges>list.length;acc.branch+=+bran;const key=(bran?"b":"s")+list.length;acc.lengths[key]=(acc.lengths[key]??0)+1;
  if(!bran)continue;
  const rt=list[0],P=new Map([[rt,[0,0,0]]]),Z=[rt],eq=[];
  for(let k=0;k<Z.length;k++){
   const v=Z[k],g=(v/(firstDiv*Q))|0,[a,c,e]=P.get(v),step=[a+1,c+ +(g>=3),e+g%3];
   for(let j=head[v];j>=0;j=nx[j]){const u=arc[j];if(id[u]!==i)continue;
    if(!P.has(u)){P.set(u,step);Z.push(u);}else eq.push(step.map((x,i)=>x-P.get(u)[i]));
   }
  }
  const f=eq.find(x=>x[0]!==0),T1=eq.reduce((a,x)=>gcd(a,x[0]),0);
  if(eq.some(([t,c,e])=>t*f[1]!==c*f[0]||t*f[2]!==e*f[0])){acc.bad.push([b,h,rr,list.length]);if(!acc.example.bad)acc.example.bad={b,h,rr,eq:eq.slice(0,50)};continue;}
  acc.T[T1]=(acc.T[T1]??0)+1;
  const ph=Array.from({length:T1},()=>new Set());for(const [t,c,e] of P.values())ph[t%T1].add((c*f[0]-t*f[1])+","+(e*f[0]-t*f[2]));
  const m=Math.min(...ph.map(s=>s.size));acc.phase[m]=(acc.phase[m]??0)+1;if(!acc.example[m])acc.example[m]={b,h,rr,T1,m,len:list.length};
 }
 for(const v of live){head[v]=pre[v]=id[v]=-1;seen[v]=0;}
}
return acc;}
const X=scan(6);
const check=[X.cyc,X.branch,X.acy,X.visit,X.T,X.phase,X.bad];
const want=[40520,7372,37,2,{8:6924,16:224,24:172,40:52},{1:7312,2:60},[]];
if(JSON.stringify(check)!==JSON.stringify(want))throw Error(JSON.stringify(check));
```
