# Three active shift-pairs on the 27-cycle: ten exact geometries

The [sharp two/three-bank result](https://github.com/eliottcassidy2000/math/commit/4a678cdd9483a854945076b8f15225092bc08719) determines whether a bank can flatten the cyclic 27 clock. The [three-template example](https://github.com/eliottcassidy2000/math/commit/f731e2ce0bdff324ec1c41414eec6c56733eb794) needs at least three active shift-pairs and realizes 13 rows. Here is the whole size semigroup at every such three-shift support, and the full minimal-template census at bank size 13.

Use the correlation defect d(k)=|S∩(S+k)|−6 for a balanced 13-element row. At the optimal bank bound every row is balanced, after replacing 14-one rows by their complements. An exact bank sums these defects to zero in each of the 13 shift pairs. An active pair means at least one row has nonzero defect there.

## Exact bank sizes at each minimal geometry

Of the 286 triples of shift pairs, exactly **82** can support an optimal bank. They form the following **ten** orbits under cyclic unit multipliers; multipliers ± are identified since the correlations are even. Representatives in the table need not be numerically lexicographic. Notation ⟨…⟩ means all nonnegative integer linear combinations, with zero omitted for a physical bank.

| Active shift pairs | Orbit size | Bank sizes |
|---|---:|---|
| {1,2,13} | 9 | ⟨4,5,6,7⟩ |
| {1,10,11} | 9 | ⟨4,5,6,7⟩ |
| {1,3,12} | 9 | ⟨6,7,8,9⟩ |
| {1,10,12} | 9 | ⟨3⟩ |
| {1,10,13} | 9 | ⟨2⟩ |
| {1,3,7} | 9 | ⟨3,5⟩ |
| {1,4,11} | 9 | ⟨3,4,5⟩ |
| {1,2,10} | 9 | ⟨5,7,9,11,13⟩ |
| {1,2,8} | 9 | ⟨2,5⟩ |
| {3,6,12} | 1 | ⟨3⟩ |

Consequently the minimum active support is three at **every** bank size b≥2. No one triple can carry both size two and size three. The single triple {1,2,8} works at every b≥2 except 3: a 2-row mask pair is (62917f,995b47); a 5-row witness is (62917f twice,5b338b twice,296abb). The 3-row bank (51965f,89be2b,a527e3) uses {4,5,6} instead. This shows why optimizing the bank length and fixing its active shift address are different constraints.

## The 13-row minimal-template census

Exactly two multiplicity triples are possible using three distinct spectra: **(2,5,6)** and **(3,4,6)**. The former gives 9 spectral banks in one unit orbit, all with three active pairs. The latter gives 27 spectral banks in three orbits: 9 banks with three active pairs and 18 with five. Thus there are exactly **two** unit orbits attaining both minimums at once. With each row normalized to size 13 and taken up to its own cyclic rotation, the two multiplicity triples give 72 and 216 banks of actual row necklaces respectively. The first half of the replay returns witness masks for both. This classification counts spectra or normalized rows as specified, not tournaments on the entire 729-site board up to all isomorphisms.

## Why the finite search decides infinitely many sizes

Enumerate every 13-one necklace, taking the least rotation. It has its lowest bit set (else rotating right strictly lowers it), and it suffices to test candidate rotations with that same bit set. This gives exactly 742,900 necklaces and 351,277 distinct correlation spectra. For the three-template census, for each ordered multiplicity split x≤y≤z and each first spectrum u, group possible second spectra v by their residue modulo z/gcd(y,z). The condition xu+yv≡0 modulo z determines this entire residue from u, after checking divisibility by gcd(y,z). Recover the third spectrum exactly as −(xu+yv)/z and look it up. No floating point, interpolation, or enumeration of 13 independent rows is needed.

For a triple of active pairs, keep the spectra with support in it. Each has coordinate sum zero, so retain just two coordinates as a vector of sup norm at most 7. A bank is a nonempty zero-sum word in these vectors, allowing repetition. The [two-dimensional Steinitz bound](https://www.mathnet.ru/eng/faa1805) lets any such word be ordered within the integer box [−14,14]², so exact bank lengths are precisely the lengths of walks returning to the origin in this finite directed graph. If b₀ is its least positive return, take the product graph with the residue of the walk length mod b₀. Let a_j be the smallest return in residue j, or infinity if there is none. Then the lengths in that residue are exactly a_j+b₀ℕ: the shortest witness can be followed by any number of b₀ loops. This proves the entire infinite semigroup rather than conjecturing it from a cutoff. The second replay enumerates just 372 signatures with at most three active pairs and computes all these residues.

## Replays

```js
const a=(()=>{

function p(x){x=x-((x>>>1)&0x55555555);x=(x&0x33333333)+((x>>>2)&0x33333333);return Math.imul((x+(x>>>4))&0x0f0f0f0f,0x1010101)>>>24;}
const F=(1<<27)-1,c=(x,k)=>p(x&(((x<<k)&F)|(x>>>(27-k))));
const MOD=(x,m)=>((x%m)+m)%m;
const H=new Map(),D=[],M=[],W=[],L=[];
function all(){let seen=0,checks=0;
 out:for(let z=(1<<12)-1;z<(1<<26);){
  const x=(z<<1)|1,u=z&-z,v=z+u;z=v+Math.floor(((v^z)>>>2)/u);
  checks++;let j=x&-2;
  while(j){const b=j&-j,k=31-Math.clz32(b);j^=b;
   if(((x>>>k)|((x<<(27-k))&F))<x)continue out;
  }
  seen++;
  let q=0;const d=Array(13);for(let i=0;i<13;i++){let z=c(x,i+1);q=q*16+z;d[i]=z-6;}
  if(!H.has(q)){H.set(q,D.length);D.push(d);M.push(x);W.push(d.reduce((v,u)=>gcd(v,Math.abs(u)),0));L.push(1);}else L[H.get(q)]++;
 }
 return [seen,checks];
}
const gcd=(a,b)=>b?gcd(b,a%b):a;
const [seen,checks]=all();const hist={};for(const w of W)hist[w]=(hist[w]??0)+1;
const enc=(v,k)=>{let q=0;for(const x of v)q=q*k+MOD(x,k);return q;};
const hh=new Map(), get=k=>{if(hh.has(k))return hh.get(k);const A=new Map();for(let i=0;i<D.length;i++){let q=enc(D[i],k);if(A.has(q))A.get(q).push(i);else A.set(q,[i]);}hh.set(k,A);return A;};
const P=Array.from({length:13},(_,j)=>j+1).filter(u=>u%3).map(u=>Array.from({length:13},(_,j)=>{let x=u*(j+1)%27;return Math.min(x,27-x)-1;}));let trials=0,ans=[],stats=[];
for(let x=1;x<=4;x++)for(let y=x;y<=6;y++){
 const z=13-x-y;if(z<y)continue;
 let g=gcd(y,z), k=z/g, a=(y/g)%k,inv=0;
 for(let i=0;i<k;i++)if((i*a)%k===1%k)inv=i;
 let at=0, count=0,first=null,SS={},orb=new Set(),masks=0;
 const J=get(k);
 main:for(let i=0;i<D.length;i++)if(W[i]%g===0){
  let K=0;for(const q of D[i])K=K*k+MOD(-(x*q/g)*inv,k);
  const A=J.get(K);if(!A)continue;
  for(const j of A){
   if(i===j)continue;
   at++;let w=0,ok=true;
   for(let b=0;b<13;b++){let t=-(x*D[i][b]+y*D[j][b])/z+6;if(t%1||t<0||t>13){ok=false;break;}w=w*16+t;}
   if(ok&&H.has(w)){let t=H.get(w);
    if(t!==i&&t!==j&&!(x===y&&i>j)&&!(y===z&&j>t)){
 count++;first??=[x,y,z,M[i].toString(16),M[j].toString(16),M[t].toString(16)];
 const v=D[i].reduce((s,q,k)=>s+ +(q!==0||D[j][k]!==0||D[t][k]!==0),0);SS[v]=(SS[v]??0)+1;
 masks+=L[i]*L[j]*L[t];
 const v1=P.map(Q=>[i,j,t].map(I=>Q.reduce((s,k)=>s*16+D[I][k]+6,0)).join(".")).sort()[0];orb.add(v1);
}
   }
  }
 }
 trials+=at;stats.push({x,y,z,at,count,first,SS,orbits:orb.size,masks});if(first)ans.push(first);
}
return {seen,checks,size:D.length,hist,trials,stats,ans};

})();
if(a.seen!==742900||a.size!==351277||a.trials!==8289||JSON.stringify(a.stats.filter(x=>x.count).map(x=>[x.x,x.y,x.z,x.count,x.orbits,x.masks]))!=="[[2,5,6,9,1,72],[3,4,6,27,3,216]]")throw Error(JSON.stringify(a));
```

```js
const a=(()=>{

function p(x){x=x-((x>>>1)&0x55555555);x=(x&0x33333333)+((x>>>2)&0x33333333);return Math.imul((x+(x>>>4))&0x0f0f0f0f,0x1010101)>>>24;}
const F=(1<<27)-1,c=(x,k)=>p(x&(((x<<k)&F)|(x>>>(27-k))));
const MOD=(x,m)=>((x%m)+m)%m;
const H=new Map(),D=[],M=[],W=[];
function all(){let seen=0,checks=0;
 out:for(let z=(1<<12)-1;z<(1<<26);){
  const x=(z<<1)|1,u=z&-z,v=z+u;z=v+Math.floor(((v^z)>>>2)/u);
  checks++;let j=x&-2;
  while(j){const b=j&-j,k=31-Math.clz32(b);j^=b;
   if(((x>>>k)|((x<<(27-k))&F))<x)continue out;
  }
  seen++;
  let q=0;const d=Array(13);for(let i=0;i<13;i++){let z=c(x,i+1);q=q*16+z;d[i]=z-6;}
  if(!H.has(q)){H.set(q,D.length);D.push(d);M.push(x);W.push(d.reduce((v,u)=>gcd(v,Math.abs(u)),0));}
 }
 return [seen,checks];
}
const gcd=(a,b)=>b?gcd(b,a%b):a;
const [seen,checks]=all();const hist={};for(const w of W)hist[w]=(hist[w]??0)+1;
const enc=(v,k)=>{let q=0;for(const x of v)q=q*k+MOD(x,k);return q;};

const getS=d=>d.reduce((s,v,i)=>s+(v?1<<i:0),0),B={};for(let i=0;i<D.length;i++){
 let u=getS(D[i]);if(p(u)>3)continue;(B[u]??=[]).push(i);
}
const out=[],N=29,Q0=14*N+14;
for(let u=0;u<8192;u++)if(p(u)===3){
 const S=[];for(let s=u;s;s=(s-1)&u)if(B[s])S.push(...B[s]);
 if(S.length<2)continue;
 const xy=Array.from({length:13},(_,i)=>i).filter(i=>u>>i&1), V=S.map(i=>[D[i][xy[0]],D[i][xy[1]]]);
 const edge=Array.from({length:N*N},(_,i)=>{const x=i%N,y=i/N|0;return V.flatMap(([dx,dy],j)=>x+dx>=0&&x+dx<N&&y+dy>=0&&y+dy<N?[[N*(y+dy)+x+dx,j]]:[]);});
 const roots=edge[Q0], dist=new Int16Array(N*N).fill(-1),A=[Q0];dist[Q0]=0;
 let b0=0;
 for(let j=0;j<A.length&&!b0;j++){const x=A[j];for(const [y] of edge[x]){if(y===Q0){b0=dist[x]+1;break;}if(dist[y]<0){dist[y]=dist[x]+1;A.push(y);}}}
 if(!b0)continue;
 let DD=new Int16Array(N*N*b0).fill(-1),parent=new Int32Array(N*N*b0),via=new Int16Array(N*N*b0),a=[Q0*b0];DD[Q0*b0]=0;
 for(let i=0;i<a.length;i++){
  const x=a[i],z=(x%b0+1)%b0,k=x/b0|0;
  for(const [y,j] of edge[k]){
   const t=y*b0+z;if(DD[t]>=0)continue;DD[t]=DD[x]+1;parent[t]=x;via[t]=j;a.push(t);
  }
 }
 const lens=Array.from(DD.slice(Q0*b0,Q0*b0+b0)), ws=lens.map((q,i)=>{
  let v=Q0*b0+i,b=[];while(q-->0){b.push(M[S[via[v]]].toString(16));v=parent[v];}return b.reverse();
 });
 out.push({trip:xy.map(x=>x+1),b0,lens,ws,v:S.length});
}
return {out,count:out.length,hist:out.reduce((s,x)=>(s[x.b0+";"+x.lens.join()]=(s[x.b0+";"+x.lens.join()]??0)+1,s),{})};

})();
const k={"4;0,5,6,7":18,"6;0,7,8,9,16,17":9,"3;0,-1,-1":10,"2;0,-1":9,"3;0,10,5":9,"3;0,4,5":9,"5;0,11,7,13,9":9,"2;0,5":9};
if(a.count!==82||Object.keys(k).some(s=>k[s]!==a.hist[s]))throw Error(JSON.stringify(a.hist));
```
