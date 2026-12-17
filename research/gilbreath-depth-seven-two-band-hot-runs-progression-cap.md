# Depth-seven two-band hot runs still force prime progressions

**Restricted result.** Let B,H≥1 and consider consecutive actual primes greater than 5 with half-gaps in {B,B+1,B+2,B+H,B+H+1,B+H+2}. If the seventh absolute differences of the half-gap tape stay above **14** and in one class modulo 4, the number of consecutive such cells is **O(log(2+B+H))**. The underlying gap word can branch. This is a depth-seven extension of the [depth-six two-band result](https://github.com/eliottcassidy2000/math/blob/1425f6b4a1313ed48be0cc0d0cdc7334dbeda169/research/gilbreath-depth-six-two-band-hot-runs-force-prime-progressions.md), not an unqualified Gilbreath theorem.

## Local reduction and finite graph

Encode a letter as (upper-band bit, offset in {0,1,2}). In each eight-letter window evaluate the seven folds as formal affine functions of H. Equal-slope subtraction becomes the absolute difference of the offsets. Otherwise the sign of the slope determines the new affine expression. The maximum adverse offsets at successive steps are **2,4,6,10,14,20,28**. Thus H≥28 guarantees the formal calculation is exact (zero at the boundary is harmless). The final slope-zero offsets lie in [0,14], and the slope-one offsets in [−28,2]. The hot window must have slope one, with a common formal offset modulo 4. When H≤12 the entire tape has range at most 14, and positive-depth differences cannot exceed its range. For each integer H=13,…,27 the literal finite replay below checks all eight-letter windows: whenever the literal value exceeds 14 it again equals the slope-one formal value. Hence the same wheel covers **every H≥1**, including overlapping bands.

Track the last seven input letters and first prime residue mod 15. Append the eighth letter only if the formal output has slope one, its offset lands in the specified class, and all nine prime residues are units modulo 15. The graph can admit extra windows since we drop the strict physical output inequality after this reduction. This is legitimate for an upper bound.

The exact replay across the 900 choices of (B mod 15, H mod 15, offset class mod 4) gives **30,612** cyclic strongly connected components, of which **1,876** branch. On a directed edge label the two-vector w by (band bit, offset) of the first letter. In every branching component the telescoping identity w=μ+F(next)−F(current) holds for a two-coordinate rational μ. Of the branching components **1,868** have period 8, and **eight** have period 16. In every case at least one time phase has a *constant two-vector potential* across all vertices in that phase. The nonbranching cycles have lengths 8,16,24. A path can pass through at most three cyclic components and at most 41 acyclic vertices.

For the component test, choose a root and compute explicit path integrals (time, upper count, offset sum) at every vertex. For each edge subtract the chosen integral at its target from the proposed integral obtained through that edge. All such discrepancies are proportional to one nonzero time discrepancy, by integer cross multiplication. Dividing its two weight coordinates by its time yields μ and hence F. The gcd of time discrepancies is the phase period. The alignment check uses the *pair* of potential values, not alignment on each coordinate at possibly different phases. This retains the physical prime stride rather than just its band count.

## Transfer to primes

In each branching component sample the aligned phase; in each simple cycle sample a single vertex. These samples are actual consecutive terms of a positive-stride arithmetic progression, spaced by at most 24 original gaps. Their common step S is at most 48(B+H+2). For an arithmetic progression of m distinct primes, every prime q≤m/2 divides S: otherwise two terms would be multiples of q. The Chebyshev primorial bound gives m=O(log(2+S)). There are at most three cyclic visits and only 41 acyclic vertices, so the whole original run obeys the claimed logarithmic bound. There is no assertion that real prime tapes have the required two bands or output residue.

## Exact replay

The routine is the public depth-six replay with its depth parameter set to seven. The low-H replay below is independent of the graph and checks the transfer to the same symbolic window alphabet.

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
if(w.count!==30612 || w.nC!==3 || w.nA!==41 ||
   w.bad.length || w.nonphase.length ||
   w.common[8]!==1868 || w.common[16]!==8 || w.onephase[1]!==1876 ||
   w.max.join()!=="2,4,6,10,14,20,28" ||
   w.outlo.join()!=="0,-28" || w.outhi.join()!=="14,2" ||
   Object.entries(w.cyc).some(([k,v])=>v>(w.branch[k]??0)&&![8,16,24].includes(+k)))
  throw Error("depth-seven wheel");
```

## Small-band-separation replay

```js
const a=new Int8Array(8), b=new Int16Array(8), t=new Int8Array(8);
const z=new Int16Array(8);
for(let n=0;n<6**8;n++){
  let m=n;
  for(let j=7;j>=0;j--){
    const k=m%6;t[j]=k;a[j]=+(k>=3);b[j]=k%3;m=(m-k)/6;
  }
  for(let layer=0;layer<7;layer++)for(let j=0;j<7-layer;j++){
    const u=a[j]-a[j+1],v=b[j]-b[j+1];a[j]=+(u!==0);
    b[j]=u?u*v:Math.abs(v);
  }
  for(let H=13;H<=27;H++){
    for(let j=0;j<8;j++) z[j]=t[j]%3+H*(t[j]>=3);
    for(let layer=0;layer<7;layer++)for(let j=0;j<7-layer;j++)
      z[j]=Math.abs(z[j]-z[j+1]);
    if(z[0]>14 && (!a[0] || z[0]!==H+b[0])) throw Error([n,H]);
  }
}
```
