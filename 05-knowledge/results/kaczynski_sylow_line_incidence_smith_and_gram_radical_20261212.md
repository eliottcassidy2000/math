# The Sylow-line incidence loses only one binary digit, but its Gram loses 190 quinary directions

For the [4-regular Sylow/line geometry](https://app.slack.com/archives/C0CR5PHT4LR/p1797070193856769) define the \(1750\times1750\) incidence matrix \(L\) between Sylow 3-subgroups and their order-three lines. **Its nonzero Smith factors are 1 repeated 1,392 times and a single 2.** There are 357 zero factors. In contrast, modulo 5 the incidence itself still has rank 1393, but \(LL^\top\) has rank 1203. Thus the \(\mathbb F_5\) row space is embedded faithfully and its restricted dot product has a radical of dimension 190. Integral incidence and nondegeneracy of a pairing are different data.

## Spectral certificate from the twelve-color scheme

Let \(R\) be the four-walk-638 relation, namely two Sylows sharing a line. The 1,750 lines are recovered as its four-cliques, and \(LL^\top=R+4I\). The verification reconstructs the 638 relation at one root by walks, propagates it by the physical generators, and then checks that each adjacent pair lies in exactly one four-clique and that every site lies in four of the cliques. This gives \(L\) without relying on a group enumeration or a choice of coloring.

The character evaluations of [the twelve-color scheme](https://github.com/eliottcassidy2000/math/commit/b71bec7dcfa84e370a83a2c4409f223e808a17f8) give the following eigenvalues of \(LL^\top\):
\[
0^{357},\ 1^{84},\ 2^{375},\ 6^{168},\ 10^{105},\ 11^{84},\ 16^1,\ 
\left(\frac{11+\sqrt{21}}2\right)^{288},\
\left(\frac{11-\sqrt{21}}2\right)^{288}.
\]
Here the conjugate pair is \(6-\omega,6-\bar\omega\), with \(\omega=(1+\sqrt{21})/2\), and its product is 25. They are positive; the rational rank is 1393. In the replay they arise from the 638 character \(2-\omega\), so the quadratic contribution to the Gram has a norm concentrated at 5, unlike the ramified ternary order comparison of the degree-99 generator.

Only primes \(2,3,5,11\) can divide a nonzero invariant factor of \(L\). Indeed the product of the nonzero Gram eigenvalues has no other prime factor. It is the sum of principal \(1393\)-minors of \(LL^\top\), hence by Cauchy–Binet the sum of squares of the \(1393\)-minors of \(L\). If reduction loses rank at a prime, that prime divides every such minor. Exact modular ranks at \(2,3,5,11\) are \(1392,1393,1393,1393\). Unit pivot elimination modulo four finds one valuation-one pivot among the nonunit columns, proving the claimed Smith list without an integer Smith elimination of the whole \(1750\times1750\) matrix.

## Two real-isospectral Gram forms have distinct 5-adic Smith lists

The transposed Gram \(L^\top L\) has exactly the same real spectrum, but rank **1142** at 5 instead of 1203. The nonzero pivots by 5-adic valuation are:

| Gram | depth 0 | depth 1 | depth 2 | depth 3 |
|---|---:|---:|---:|---:|
| \(LL^\top\) | 1203 | 145 | 26 | 19 |
| \(L^\top L\) | 1142 | 145 | 36 | 70 |

These counts already sum to 1393 and therefore rule out all higher depths. The determinant valuations of the row and column discriminant forms are respectively 254 and 427. Their sum is the independently forced 681: if \(U,V\) are primitive column bases of the rational column and row spaces, write \(L=USV^\top\) with \(S\) integral and a unit determinant at 5 by the incidence Smith form. The product of nonzero Gram eigenvalues is \((\det S)^2\det(U^\top U)\det(V^\top V)\). At 5 that product has valuation \(105+2\cdot288=681\). Primitivity of the common incidence preserves the total, but the two views split it differently, even though their real spectra agree.

## Replay

Use [Gauss's triangle generator](https://github.com/eliottcassidy2000/math/blob/378872929cbfea4c87317d28878211222b9c95f0/05-knowledge/results/gauss_hoffman_singleton_positive_triangle_hole_and_one_layer_repair_20261212.md) up to eidx (excluded), and append:

```js
const data={trips,E,S};
const z=(()=>{const encoded=["00010203040m0n0o0k0l0j0f0g0h0i0b0c0d0e0a08090506070z101112130u0v0w0x0y0p0q0r0s0t191a1b1c1d1415161718","000115080z0f0g1c030x0r0t0e0d0c05060w0n1d0k0l130i160p0q0a0s0b0u100h0912040v180y0m19020o1b11141a17070j","00040302010c0b0a0e0d0o0n0m0l0k06050908070i0h0g0f0j191d1c1b1a0u0y0x0w0v14181716150p0t0s0r0q0z13121110","07060509080g0f0j0i0h00040302010e0d0c0b0a0n0m0l0k0o14181716150r0q0p0t0s131211100z1a191d1c1b0x0w0v0u0y","0100040y0v0j0f1b0l170d0s0n0o11070r0h12061c0a0b16091a0p1d0k05150z18080m0q140t0g0e020u030w0x1019130c0i"];
const {trips,E,S}=data,n=trips.length, V=525;
const A=Array.from({length:V},()=>[]);
for(const t of trips)for(const x of t)for(const y of t)if(x!==y&&!A[x].includes(y))A[x].push(y);
if(A.some(r=>r.length!==20))throw Error("K degree");
const D=[], neg=[];
for(const t of trips){
 const p1=new Int8Array(V),p2=new Int8Array(V);
 for(const i of t)for(const j of A[i])p1[j]++;
 for(let j=0;j<V;j++)if(p1[j])for(const k of A[j])p2[k]+=p1[j];
 const X=Uint8Array.from(p1,(a,i)=>+(a===1||!p2[i]));
 if(X.reduce((s,x)=>s+x,0)!==90)throw Error("negative count");
 const L=trips.flatMap((u,i)=>u.every(j=>X[j])?[i]:[]);
 if(L.length!==30||new Set(L.flatMap(i=>trips[i])).size!==90)throw Error("matching");
 neg.push(X);D.push(L);
}
for(let i=0;i<n;i++)for(const j of D[i])if(!D[j].includes(i)||i===j)throw Error("non symmetric");
const lk=new Map(E.map(([i,j],a)=>[i*50+j,a]));
const sm=new Map(S.map((r,i)=>[r.slice().sort((a,b)=>a-b).join(),i]));
const tm=new Map(trips.map((t,i)=>[[Math.min(t[0],t[1]),Math.max(t[0],t[1]),t[2]].join(),i]));
const perms=encoded.map(s=>s.match(/../g).map(x=>parseInt(x,36))).map(g=>{
 const pe=E.map(([i,j])=>{const a=g[i],b=g[j];return lk.get(Math.min(a,b)*50+Math.max(a,b));});
 const ps=S.map(t=>sm.get(t.map(e=>pe[e]).sort((a,b)=>a-b).join()));
 return trips.map(([a,b,e])=>tm.get([Math.min(ps[a],ps[b]),Math.max(ps[a],ps[b]),pe[e-350]+350].join()));
});
const q=[0],seen=new Set(q);
for(const u of q)for(const p of perms){const t=p[u];if(t===undefined)throw Error("bad generator image");if(!seen.has(t)){seen.add(t);q.push(t);}}
if(q.length!==n)throw Error("not transitive");
for(const p of perms)for(let i=0;i<n;i++)for(const j of D[i])if(!D[p[i]].includes(p[j]))throw Error("not a negative-patch symmetry");

let parts=[[0],Array.from({length:n-1},(_,i)=>i+1)], Q, rounds=[];
while(1){
 const k=parts.length,col=new Uint8Array(n),P=[];
 parts.forEach((t,i)=>t.forEach(j=>col[j]=i));
 const cnt=j=>{const c=new Uint8Array(k);for(const i of D[j])c[col[i]]++;return [...c];};
 for(const p of parts){const M=new Map();for(const j of p){const x=cnt(j).join();const t=M.get(x);if(t)t.push(j);else M.set(x,[j]);}P.push(...M.values());}
 rounds.push(P.length);
 if(P.length===k){Q=parts.map(p=>cnt(p[0]));break;}parts=P;
}
return {D,perms};})();
const line=(()=>{

const {D,perms}=z,N=D.length;
let v=D.map((_,i)=>+(i===0));for(let k=0;k<4;k++)v=D.map(t=>t.reduce((s,j)=>s+v[j],0));
const B=Array(N),q=[0];B[0]=v.flatMap((x,i)=>x===638?[i]:[]).sort((a,b)=>a-b);
for(const i of q)for(const p of perms){const t=p[i], n=B[i].map(j=>p[j]).sort((a,b)=>a-b);if(!B[t]){B[t]=n;q.push(t)}else if(B[t].some((j,a)=>j!==n[a]))throw Error("B orbit");}
const I=Array.from({length:N},()=>[]),cl=[],seen=new Set();
for(let i=0;i<N;i++)for(const j of B[i])if(j>i){
 const c=[i,j,...B[i].filter(k=>B[j].includes(k))].sort((a,b)=>a-b);
 if(c.length!==4||c.some(x=>c.some(y=>x!==y&&!B[x].includes(y))))throw Error("line");
 const key=c.join();if(!seen.has(key)){seen.add(key);for(const a of c)I[a].push(cl.length);cl.push(c);}
}
if(cl.length!==N||I.some(l=>l.length!==4))throw Error("incidence");
return {I,cl,B};})();

function modrank(I,p){
 const n=I.length,M=I.map(v=>{const r=new Uint16Array(n);for(const i of v)r[i]=(r[i]+1)%p;return r;});
 const tb=Array.from({length:p},(_,a)=>Uint16Array.from({length:p*p},(_,x)=>(Math.floor(x/p)+p-a*(x%p)%p)%p)), iv=Array.from({length:p},(_,a)=>Array.from({length:p},(_,i)=>i).find(i=>a*i%p===1)||0);
 let g=0;
 for(let j=0;j<n;j++){
  let k=g;while(k<n&&!M[k][j])k++;
  if(k===n)continue;[M[g],M[k]]=[M[k],M[g]];
  const r=M[g],a=iv[r[j]];
  for(let k=g+1;k<n;k++){const t=M[k];if(!t[j])continue;
   const q=tb[t[j]*a%p];t[j]=0;for(let i=j+1;i<n;i++)if(r[i])t[i]=q[t[i]*p+r[i]];
  }g++;
 }return g;
}
function valuations(T,p,e){
 let M=T.map(r=>r.slice()), m=p**e, out=[];
 for(let j=0;j<e;j++,m/=p){
 let k=0;
 while(k<Math.min(M.length,M[0].length)){
 let u=-1,v; for(let i=k;i<M.length&&u<0;i++)for(let l=k;l<M[0].length;l++)if(M[i][l]%p){u=i;v=l;break}
 if(u<0)break;
 [M[k],M[u]]=[M[u],M[k]];for(const r of M)[r[k],r[v]]=[r[v],r[k]];
 let l=1;while(M[k][k]*l%m!==1)l++;for(let i=k+1;i<M.length;i++){const c=M[i][k]*l%m;if(c)for(let t=k;t<M[0].length;t++)M[i][t]=((M[i][t]-c*M[k][t])%m+m)%m;}
 k++;
 }
 out.push(k); if(k===M.length||k===M[0].length)break;M=M.slice(k).map(r=>r.slice(k).map(x=>{if(x%p)throw Error("not divisible");return x/p}));
 }
 return out;
}
const dims=[2,3,5,7,11].map(p=>modrank(line.I,p));if(dims.join()!=="1392,1393,1393,1393,1393")throw Error("incidence");
const n2=valuations(line.I.map(r=>Array.from({length:line.I.length},(_,i)=>+r.includes(i))),2,3);if(n2.join()!=="1392,1,0")throw Error("2-adic valuations");

if(modrank(line.B.map((r,i)=>[i,i,i,i,...r]),5)!==1203)throw Error("Gram reduction");



const aa=valuations(line.B.map((r,i)=>line.B.map((_,j)=>j===i?4:Number(r.includes(j)))),5,5);
const bb=valuations(line.cl.map(v=>{const r=Array(line.cl.length).fill(0);for(const i of v)for(const j of line.I[i])r[j]++;return r;}),5,5);
if(aa.join()!=="1203,145,26,19,0"||bb.join()!=="1142,145,36,70,0")throw Error("paired 5-adic Smith");
```
