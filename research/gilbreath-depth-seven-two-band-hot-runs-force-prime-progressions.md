# Depth-seven two-band Gilbreath runs still force an exact prime progression

**Restricted actual-prime theorem.** Let B,H≥1 be integers. Suppose a run of consecutive primes greater than 5 has half-gaps in the two width-two bands {B,B+1,B+2} and {B+H,B+H+1,B+H+2}. Suppose its seventh absolute-difference row stays strictly above **14** and in one class modulo 4. Then the run has length O(log(2+B+H)), with an absolute constant. This extends the [depth-six graph criterion and replay](https://github.com/eliottcassidy2000/math/blob/1425f6b4a1313ed48be0cc0d0cdc7334dbeda169/research/gilbreath-depth-six-two-band-hot-runs-force-prime-progressions.md); the general wall remains open.

## Literal window reduction

A letter labels a pair (upper-band bit, offset 0,1,2). Enumerate its 6^8 possible eight-letter windows, carrying the formal affine pair (a,b) for aH+b. When subtracting equal slopes, take the absolute value of the constant difference. For unequal slopes orient by the slope and track the remaining signed offset. At successive heights the worst offset opposing the formal sign is 2,4,6,10,14,20,28. The seventh slope-zero outputs are in [0,14]; slope-one offsets are in [−28,2].

For H≥28 the symbolic evolution is exact. For 20≤H<28 the first six levels are already exact, and if the final sign flips, its absolute value is at most 28−H≤8, so it cannot be in the hot row. For H≤12 every literal level is bounded by the input range H+2≤14. It remains to check only H=13,…,19; the replay verifies every literal cell >14 is the formal slope-one value there. Therefore every hot literal run is represented in the symbolic slope-one graph.

## Wheel certificate and prime consequence

For each (B,H) modulo 15 and each output class modulo 4, the graph retains the prior seven letters and first prime's residue mod 15. Appending an eighth letter checks all nine prime addresses and the formal output class. The 900 finite settings give:

| Quantity | Exact result |
|---|---:|
| Cyclic strongly connected components | 30612 |
| Branching cyclic components with common constant phase of period 8 | 1868 |
| Branching cyclic components with common constant phase of period 16 | 8 |
| Branching cyclic components without a common constant phase | 0 |
| Longest simple cycle | 24 |
| Maximum cyclic components on a path | 3 |
| Maximum acyclic vertices on a path | 41 |

“Common constant phase” means a phase for which **both** the upper-band count and the within-band offset have the same path potential across all states in that phase. The component replay assigns each internal edge its time increment and its first letter's two weights. It checks that all discrepancies between path signatures are proportional to one nonzero-time discrepancy, so both weights split as a constant drift plus a change of state potential. The gcd of the time discrepancies gives the cyclic phase grading. For each branching component the replay checks a phase on which the two-coordinate potential is constant. This makes the full accumulated prime gap identical across successive occurrences of that phase, not merely congruent, while a simple component can be sampled at one fixed vertex.

A long path must spend a fixed positive fraction of its time in one cyclic component. Sampling that phase or vertex gives distinct actual primes in arithmetic progression with positive step at most 48(B+H+2). If the progression has M terms, each prime q≤M/2 must divide the step: otherwise there are at least two terms divisible by q. The Chebyshev primorial bound gives M=O(log(2+B+H)), hence the same bound for the original run. This is not a proof that an arbitrary prime-gap strip, or a leading-one failure, has the required two bands and fixed output residue.

## Replay

The graph traversal below is the depth-six replay adapted to depth seven; the final small-H sweep is separate.

```js
function run(d){
const p=15,K=6,L=K**d,V=p*L,mask0=0x7fff,ok=Array.from({length:15},(_,r)=>r%3!==0&&r%5!==0).reduce((s,v,r)=>s+(v?1<<r:0),0);
const rot=Array.from({length:p},(_,s)=>((ok>>>s)|(ok<<(15-s)))&mask0);
const digits=new Uint8Array(K*L*(d+1)),outcode=[[],[],[],[]],a=new Int8Array(d+1),b=new Int16Array(d+1),max=Array(d).fill(0),outlo=[1e9,1e9],outhi=[-1e9,-1e9];
for(let j=0;j<K*L;j++){
 let z=j,o=j*(d+1);for(let i=d;i>=0;i--){const k=z%K;digits[o+i]=k;a[i]=+(k>=3);b[i]=k%3;z=Math.floor(z/K);}
 for(let i=0;i<d;i++)for(let q=0;q<d-i;q++){const u=a[q]-a[q+1],v=b[q]-b[q+1];a[q]=+(u!==0);b[q]=u===0?Math.abs(v):u*v;if(u)max[i]=Math.max(max[i],-u*v);}
 outlo[a[0]]=Math.min(outlo[a[0]],b[0]);outhi[a[0]]=Math.max(outhi[a[0]],b[0]);
 if(a[0])outcode[(b[0]%4+4)%4].push(j);
}
const head=new Int32Array(V).fill(-1), pre=new Int32Array(V), low=new Int32Array(V), id=new Int32Array(V), stack=new Int32Array(V), active=new Int32Array(V), used=new Uint8Array(V);
const to=new Int32Array(8*K*L), nx=new Int32Array(to.length), steps=new Uint8Array(K);
const gcd=(a,b)=>b?gcd(b,a%b):Math.abs(a);
let count=0,cyc={},branch={},common={},onephase={},bad=[],nonphase=[],nC=0,nA=0;
for(let B=0;B<15;B++)for(let H=0;H<15;H++)for(let f=0;f<4;f++){
let ac=0,ne=0;
for(let x=0;x<K;x++)steps[x]=2*(B+x%3+H*+(x>=3))%15;
for(const j of outcode[f]){
 const base=j*(d+1),st=steps[digits[base]];
 let m=ok&rot[st],z=st;
 for(let h=1;h<=d&&m;h++){z+=steps[digits[base+h]];if(z>=15)z-=15;m&=rot[z];}
 if(!m)continue;
 const i=Math.floor(j/K)*15,k=(j%L)*15;
 for(;m;m&=m-1){const r=31-Math.clz32(m&-m),u=i+r,v=k+(r+st)%15;if(!used[u]){used[u]=1;active[ac++]=u}if(!used[v]){used[v]=1;active[ac++]=v}to[ne]=v;nx[ne]=head[u];head[u]=ne++;}
}
let tim=0,sp=0, comps=[];
for(let i=0;i<ac;i++){pre[active[i]]=-1;id[active[i]]=-1;}
function dfs(v){pre[v]=low[v]=tim++;stack[sp++]=v;
 for(let h=head[v];h!==-1;h=nx[h]){const u=to[h];if(pre[u]===-1){dfs(u);low[v]=Math.min(low[v],low[u]);}else if(id[u]===-1)low[v]=Math.min(low[v],pre[u]);}
 if(low[v]===pre[v]){const C=[];let u;do{u=stack[--sp];id[u]=comps.length;C.push(u);}while(u!==v);comps.push(C);}
}
for(let i=0;i<ac;i++)if(pre[active[i]]===-1)dfs(active[i]);
const dC=[],dA=[];
for(let y=0;y<comps.length;y++){
 const C=comps[y],v=C[0],E=new Map();let br=false,cyclic=false,Cmax=0,Amax=0;
 for(const x of C){const ee=[];for(let h=head[x];h!==-1;h=nx[h]){const u=to[h];if(id[u]===y)ee.push(u);else {Cmax=Math.max(Cmax,dC[id[u]]);Amax=Math.max(Amax,dA[id[u]]);}}if(ee.length)cyclic=true;if(ee.length>1)br=true;E.set(x,ee);}
 dC[y]=Cmax+(cyclic?1:0);dA[y]=Amax+(cyclic?0:1);nC=Math.max(nC,dC[y]);nA=Math.max(nA,dA[y]);
 if(!cyclic)continue;count++;cyc[C.length]=(cyc[C.length]??0)+1;
 if(!br)continue;branch[C.length]=(branch[C.length]??0)+1;
 const P=new Map([[v,[0,0,0]]]),Q=[v],eq=[];
 for(let i=0;i<Q.length;i++){const x=Q[i],letter=Math.floor(x/(p*K**(d-1))),[t,h,s]=P.get(x);
 for(const u of E.get(x)){const w=[t+1,h+(letter>=3?1:0),s+letter%3];if(!P.has(u)){P.set(u,w);Q.push(u);}else eq.push(w.map((z,i)=>z-P.get(u)[i]));}}
 const z=eq.find(x=>x[0]),T=eq.reduce((s,e)=>gcd(s,e[0]),0);const e=eq.find(([t,h,s])=>h*z[0]!==t*z[1]||s*z[0]!==t*z[2]);
 if(e){bad.push([B,H,f,C.length,T,z,e]);continue;}common[T]=(common[T]??0)+1;
 const sets=Array.from({length:T},()=>new Set());for(const [t,h,s] of P.values())sets[t%T].add([h*z[0]-t*z[1],s*z[0]-t*z[2]].join());
 const small=Math.min(...sets.map(S=>S.size));onephase[small]=(onephase[small]??0)+1;if(small>1)nonphase.push([B,H,f,C.length,T,small]);
}
for(let i=0;i<ac;i++){const u=active[i];head[u]=-1;used[u]=0;}
}
return {max,outlo,outhi,count,cyc,branch,common,onephase,nC,nA,bad,nonphase};
}
const w=run(7);
if(w.count!==30612 || w.nA!==41 || w.nC!==3 || w.bad.length ||
   w.nonphase.length || w.common[8]!==1868 || w.common[16]!==8 ||
   w.onephase[1]!==1876 || w.max.join()!=="2,4,6,10,14,20,28" ||
   w.outlo.join()!=="0,-28" || w.outhi.join()!=="14,2") throw Error("depth-seven wheel");
const loops=Object.entries(w.cyc).filter(([j,n])=>n>(w.branch[j]||0)).map(([j])=>+j);
if(Math.max(...loops)!==24)throw Error("simple cycles");
const a=new Int8Array(8),b=new Int8Array(8),x=new Int8Array(8),r=new Int8Array(8);
for(let j=0;j<6**8;j++){
  let q=j;
  for(let i=7;i>=0;i--){const k=q%6;x[i]=k;a[i]=+(k>=3);b[i]=k%3;q=Math.floor(q/6);}
  for(let d=7;d>0;d--)for(let i=0;i<d;i++){const y=a[i]-a[i+1],z=b[i]-b[i+1];a[i]=+(y!==0);b[i]=y?y*z:Math.abs(z);}
  for(let H=13;H<=19;H++){
    for(let i=0;i<8;i++)r[i]=x[i]%3+H*+(x[i]>=3);
    for(let d=7;d>0;d--)for(let i=0;i<d;i++)r[i]=Math.abs(r[i]-r[i+1]);
    if(r[0]>14&&(!a[0]||r[0]!==H+b[0]))throw Error("small H");
  }
}
```
