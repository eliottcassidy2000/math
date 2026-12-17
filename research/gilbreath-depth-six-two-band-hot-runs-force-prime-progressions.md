# Depth-six two-band Gilbreath runs force an exact prime progression

**Restricted theorem.** Let B,H≥1 be integers, and take a run of consecutive actual primes greater than 5 whose half-gaps lie in {B,B+1,B+2,B+H,B+H+1,B+H+2}. If every sixth difference of the half-gap tape is greater than 10 and in one residue class mod 4, the number of those consecutive cells is O(log(2+B+H)), with an absolute constant. This extends the [depth-five potential argument](https://github.com/eliottcassidy2000/math/blob/238eddfbd5cb4b232f182e7d462229c16b8b0d24/research/gilbreath-depth-five-potential-balanced-branching-components.md), not the general Gilbreath wall.

## Finite reduction

In a seven-letter window use (upper-band bit,within-band offset) as the alphabet. Track formal affine values aH+b under absolute differences. An equal-slope subtraction is the constant absolute difference; if slopes differ, choose the sign of the slope. Exhaustive enumeration of the 279,936 windows finds worst opposite offsets 2,4,6,10,14,20 across the six depths. For H≥20 the formal sign choice is therefore sound, even at equality. Final slope zero lies in [0,10] and slope one has offset in [−20,2]. For H=1,…,19 a second direct sweep checks that whenever the literal sixth value exceeds 10, it agrees exactly with the slope-one formal value. No such window exists for H≤8. This also works for overlapping input bands.

For each (B,H) mod 15 and each class of the slope-one offset mod 4, use a wheel digraph retaining six letters and first prime residue. An edge appends the seventh letter, checks all eight prime addresses for coprimality to 15, and retains the appropriate slope-one offset. This includes every hot window, although the symbolic graph can include extra windows that fail the strict >10 inequality. Across all 900 settings the replay gives:

- **12,568** cyclic components, including **768** branching ones. A path can visit at most two cyclic components and at most 29 acyclic vertices.
- The simple cycles have length 8 (11,776) or 16 (24).
- Branching (size,count) pairs: (15,376),(16,60),(18,26),(22,176),(24,24),(25,10),(27,24),(30,4),(34,40),(36,12),(40,16).
- All branching components have time gcd 8 and a phase whose two-coordinate potential is constant.

For an internal edge u→v let w(u) be the vector (upper-band bit,within-band offset) of its first letter. A chosen path from the root of each strongly connected component supplies P(u)=(time,upper count,offset sum). For every edge the replay checks that P(u)+(1,w(u))−P(v) is proportional to one nonzero-time discrepancy. This gives the exact identity w(u)=μ+F(v)−F(u) for a two-coordinate rational μ. The gcd of time discrepancies gives the phase grading; for each branch some phase has a single F value. All comparisons use integer cross-products.

Successive appearances of this phase, every eight steps, have the same full prime stride, since the state term cancels for both coordinates. In a simple cycle sample a fixed vertex instead. In a long strip, one cyclic component carries a fixed fraction of the time. Consequently a fixed-density subsequence of the **actual primes** is an arithmetic progression with positive step at most 32(B+H+2). A prime q not dividing that step and at most half the progression length would give two multiples of q, impossible among distinct primes. The elementary Chebyshev bound on the logarithm of the resulting primorial proves the logarithmic cap. This is the one-offset branch of the [finite-drift transfer](gilbreath-rational-drift-odd-prime-phase-compression.md); arbitrary actual prime gaps are not forced into the two bands here.

## Exact replay (JavaScript)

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
const w=run(6);
if(w.count!==12568 || w.nA!==29 || w.nC!==2 || w.bad.length ||
   w.nonphase.length || w.common[8]!==768 || w.onephase[1]!==768 ||
   w.max.join()!=="2,4,6,10,14,20" ||
   w.outlo.join()!=="0,-20" || w.outhi.join()!=="10,2") throw Error("depth-six wheel");
if(run(5).count!==3880) throw Error("depth-five control");

const x=Array(7).fill(0);
for(let j=0;j<6**7;j++){
 let t=j;
 for(let i=6;i>=0;i--){x[i]=t%6;t=Math.floor(t/6);}
 const W=x.map(a=>[+(a>=3),a%3]);
 for(let i=0;i<6;i++)for(let k=0;k<6-i;k++){
  const a=W[k][0]-W[k+1][0],b=W[k][1]-W[k+1][1];
  W[k]=[+(a!==0),a?a*b:Math.abs(b)];
 }
 for(let H=1;H<20;H++){
  const z=x.map(a=>a%3+H*+(a>=3));
  for(let i=0;i<6;i++)for(let k=0;k<6-i;k++)z[k]=Math.abs(z[k]-z[k+1]);
  if(z[0]>10 && (H<=8 || W[0][0]!==1 || z[0]!==H+W[0][1])) throw Error("low H");
 }
}
```

## Transfer to the one-parity-bit bound

The [independent one-parity-bit extension](https://github.com/eliottcassidy2000/math/blob/ae716cbd4a0b83c0400a39588c044bdde33f88bf/research/littlewood-gilbreath-depth-six-one-parity-bit-two-offset-bound.md) pools the two offset classes of each parity and needs at most two phase offsets. It was stated for H≥20. The low-H check above applies **before** either the mod-4 or mod-2 grouping, so every actual hot window for H=1,…,19 lies in exactly the correct one-parity supergraph too. No wheel counts or stride argument change. Thus that O(log²(2+B+H)) bound holds for all positive H, under the same two-band and fixed-output-parity assumptions. In particular H≤8 yields no hot window at all. This is a scope extension, not another graph census or a bound for arbitrary actual prime-gap tapes.
