# The 1750-state repair graph generates a rank-12 association scheme

The [negative-patch Hoffman–Singleton repair graph](https://github.com/eliottcassidy2000/math/commit/bfca90e9ed3e3cbf0d89f76adc03b0b3756d4d07) has eight adjacency eigenvalues, but its coherent pair geometry has **rank 12**. Comparing the first four walk counts gives precisely those 12 relations. Their matrices form a commutative association scheme, rather than simply an equitable partition about one triangle.

For repair adjacency \(N\), take the signature
\[
 (I_{uv},N_{uv},(N^2)_{uv},(N^3)_{uv},(N^4)_{uv}).
\]
For each fixed \(u\) the signatures and valencies are:

| 0, 1, 2, 3, 4 walk counts | Valency |
|---|---:|
| 1, 0, 30, 42, 2802 | 1 |
| 0, 0, 0, 4, 312 | 27 |
| 0, 0, 0, 11, 435 | 432 |
| 0, 1, 1, 95, 617 | 18 |
| 0, 0, 0, 11, 400 | 216 |
| 0, 0, 3, 16, 706 | 144 |
| 0, 0, 0, 21, 381 | 144 |
| 0, 0, 0, 15, 415 | 432 |
| 0, 0, 1, 10, 509 | 108 |
| 0, 0, 1, 17, 507 | 144 |
| 0, 0, 2, 22, 582 | 72 |
| 0, 1, 2, 91, 638 | 12 |

The three-walk signatures give 11 classes, merging the two rows with third count 11. The fourth walk makes the last split. This means four is the first order in this particular sequence of simultaneous walk reads; it is not a lower bound on arbitrary nonlinear probes. The ordinary distance shells have sizes \(1,30,468,1251\). Distance alone is already too coarse on neighbors, which can share either one or two common neighbors.

## Exact closure check

The replay constructs the switch triangles and defines two triangles as adjacent in \(N\) if one lies entirely in the other's negative patch. It verifies this makes the 30-regular symmetric graph. The given [five physical permutations](https://github.com/eliottcassidy2000/math/commit/bd049c8038349304d01b8e114a40b352ee1e1162) preserve the base graph and act transitively on the 1750 triangles; equivariance of the negative-patch construction makes them transitive automorphisms of \(N\). Thus it is enough to fix one triangle \(u\) when certifying the association parameters.

The code still constructs all pair relations. For every \(v\) and for each two relation labels \(i,j\), it counts sites \(w\) whose \((u,w)\) label is \(i\) and whose \((w,v)\) label is \(j\). The 144 counts depend only on the relation of \((u,v)\); they agree for every \(v\) in each of the 12 classes. Consequently products of relation matrices are integral linear combinations of the relation matrices. Every relation is symmetric, so products commute by transposition. The partition includes the diagonal and covers all pairs, giving an association scheme. It is the *minimal* coherent closure containing \(N\): every such algebra contains the first four powers and is closed under entrywise products, so indicator matrices of their simultaneous value classes already belong to it. Conversely the verified scheme itself is coherent and contains \(N\).

This proves the distinction between the eight-dimensional ordinary adjacency algebra and the twelve-dimensional coherent algebra. It does not assume the relation classes are orbits of the full point stabilizer (a separate Schurian question), nor that the Hoffman–Singleton template extends to degree 57.

## Integer replay

```js
const H=Array.from({length:50},()=>[]);function e(a,b){H[a].push(b);H[b].push(a)}
for(let i=0;i<5;i++)for(let x=0;x<5;x++){
e(5*i+x,5*i+(x+1)%5);e(25+5*i+x,25+5*i+(x+2)%5);
for(let j=0;j<5;j++)e(5*i+x,25+5*j+(x+i*j)%5)
}
const E=[];for(let i=0;i<50;i++)for(const j of H[i])if(j>i)E.push([i,j]);E.sort(([a,b],[c,d])=>a-c||b-d);
const bits=E.map((_,i)=>1n<<BigInt(i)),I=new Map(bits.map((x,i)=>[x,i]));
const A=E.map(([a,b])=>E.reduce((m,[u,v],j)=>a!==u&&a!==v&&b!==u&&b!==v&&!H[a].includes(u)&&!H[a].includes(v)&&!H[b].includes(u)&&!H[b].includes(v)?m|bits[j]:m,0n));
const S=[];let calls=0;
function walk(P,Q){calls++;if(Q.length===10){S.push(Q);return;}
 let order=[],color=[],left=P;
 for(let c=1;left;c++){let B=left;while(B){const k=B&-B,j=I.get(k);order.push(j);color.push(c);left^=k;B&=~(k|A[j]);}}
 for(let i=order.length-1;i>=0;i--){if(Q.length+color[i]<10)return;let j=order[i];walk(P&A[j],[...Q,j]);P^=bits[j];}
}
walk((1n<<BigInt(E.length))-1n,[]);
const n=S.length;if(n!==350)throw Error('matching count');

const em=S.map(v=>v.reduce((s,i)=>s|bits[i],0n)),vm=S.map(v=>v.reduce((s,i)=>s|(1n<<BigInt(E[i][0]))|(1n<<BigInt(E[i][1])),0n));
function pc(x){let n=0;while(x){x&=x-1n;n++;}return n;}
const par=Array(n).fill(-1);par[0]=0;let que=[0];for(const a of que)for(let b=0;b<n;b++)if(pc(em[a]&em[b])===1&&pc(vm[a]&vm[b])===2&&par[b]<0){par[b]=1-par[a];que.push(b);}
const F=[], used=S.map(()=>new Set());
for(let i=0;i<350;i++)if(par[i]===0)for(let j=0;j<350;j++)if(par[j]===1&&pc(em[i]&em[j])===1&&pc(vm[i]&vm[j])===2){
 const e=I.get(em[i]&em[j]);F.push([i,j,350+e]);used[i].add(e);used[j].add(e);
}
if(F.length!==1750||used.some((t,i)=>t.size!==10||S[i].some(e=>!t.has(e))))throw Error("switch labels");

const Kadj=Array.from({length:525},()=>[]);for(const f of F)for(const i of f)for(const j of f)if(i!==j)Kadj[i].push(j);
if(Kadj.some(L=>new Set(L).size!==20))throw Error("K batch");
const Q=F.map(f=>{
 const v=new Int16Array(525),w=new Int16Array(525),x=new Int16Array(525);
 for(const i of f){v[i]=1;for(const j of Kadj[i])w[j]++;}
 for(let i=0;i<525;i++)if(w[i])for(const j of Kadj[i])x[j]+=w[i];
 const a=v.map((z,i)=>2+10*z+5*w[i]-x[i]);
 if(a.some(x=>x!==0&&x!==2)||a.reduce((a,b)=>a+b,0)!==180)throw Error("negative patch");
 return F.flatMap((g,i)=>g.every(j=>a[j]===2)?[i]:[]);
});
if(Q.some((z,i)=>z.length!==30||z.includes(i)||z.some(j=>!Q[j].includes(i))))throw Error("neighbor");
const encoded=["00010203040m0n0o0k0l0j0f0g0h0i0b0c0d0e0a08090506070z101112130u0v0w0x0y0p0q0r0s0t191a1b1c1d1415161718","000115080z0f0g1c030x0r0t0e0d0c05060w0n1d0k0l130i160p0q0a0s0b0u100h0912040v180y0m19020o1b11141a17070j","00040302010c0b0a0e0d0o0n0m0l0k06050908070i0h0g0f0j191d1c1b1a0u0y0x0w0v14181716150p0t0s0r0q0z13121110","07060509080g0f0j0i0h00040302010e0d0c0b0a0n0m0l0k0o14181716150r0q0p0t0s131211100z1a191d1c1b0x0w0v0u0y","0100040y0v0j0f1b0l170d0s0n0o11070r0h12061c0a0b16091a0p1d0k05150z18080m0q140t0g0e020u030w0x1019130c0i"];
const gs=encoded.map(z=>z.match(/../g).map(t=>parseInt(t,36)));
const eIds=new Map(E.map(([a,b],i)=>[50*a+b,i])),sIds=new Map(em.map((t,i)=>[t,i]));
const fKey=(i,j,e)=>[Math.min(i,j),Math.max(i,j),e].join(":");
const fIds=new Map(F.map(([i,j,e],k)=>[fKey(i,j,e),k]));
const perms=gs.map(g=>{
 for(let i=0;i<50;i++)for(let j=0;j<50;j++)if(H[i].includes(j)!==H[g[i]].includes(g[j]))throw Error("generator");
 const ge=E.map(([a,b])=>eIds.get(50*Math.min(g[a],g[b])+Math.max(g[a],g[b])));
 const gs=S.map(z=>sIds.get(z.reduce((s,e)=>s|bits[ge[e]],0n)));
 return F.map(([i,j,e])=>fIds.get(fKey(gs[i],gs[j],350+ge[e-350])));
});
const seen=new Set([0]);for(const i of seen)for(const p of perms)seen.add(p[i]);if(seen.size!==1750||seen.has(undefined))throw Error("transitivity");
{const n=Q.length,ids=new Map(),rel=[];
for(let u=0;u<n;u++){
 const a=new Uint8Array(n),v=new Int32Array(n),w=new Int32Array(n);
 const V=[v];v[u]=1;
 for(let t=1;t<=4;t++){
  const w=new Int32Array(n),v=V[t-1];
  for(let i=0;i<n;i++){let h=0;for(const j of Q[i])h+=v[j];w[i]=h;}
  V.push(w);
 }
 for(let i=0;i<n;i++){
  const k=V.map(v=>v[i]).join(":");
  if(!ids.has(k))ids.set(k,ids.size);a[i]=ids.get(k);
 }
 rel.push(a);
}
const rank=ids.size, templates=[];
for(let v=0;v<n;v++){
 const k=rel[0][v], a=new Uint16Array(rank*rank);
 for(let z=0;z<n;z++)a[rank*rel[0][z]+rel[z][v]]++;
 if(templates[k]===undefined)templates[k]=a;
 else if(a.some((z,i)=>z!==templates[k][i]))throw Error("not coherent:"+v);
}
console.log(rank,[...ids].map(([s,k])=>[s,[...rel[0]].filter(j=>j===k).length]));
}
```
