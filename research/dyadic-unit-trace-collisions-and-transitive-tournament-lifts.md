# Hiding a binary determinant unit: exact first case and transitive lifts

Consider literal 0–1 tournament adjacency matrices. A hidden unit means that two same-size tournaments have all integer power traces equal modulo p^r but their normalized determinants det(I−tA) differ modulo p. This is stronger than merely hiding a nontransitive board. The [odd-prime result and logarithmic derivative lower bound](https://github.com/eliottcassidy2000/math/commit/c06e9d5b9f67bbc7e175f01a751b36a4331588f1) give sharp size p^r for odd primes and a lower bound at 2. Here the minimum at modulus four is **six**, not four. At modulus eight it lies in **[10,12]** even if neither board need be transitive.

## Dyadic census: compare arbitrary trace-matched pairs

For two order-n polynomials D,E with constant term 1, the ordinary generating trace difference is t(E′D−D′E)/(DE). Its numerator is a polynomial of degree at most 2n. Thus enumerating just the first 2n traces modulo the desired modulus is conclusive: the numerator vanishes iff those terms vanish. The trace signature is computed by multiplication by D and recurrence, never dividing by an index after it is reduced.

Through order eight use the [exact canonical tournament census](https://github.com/eliottcassidy2000/math/commit/242415490de0ba83bd606bddafde3e621892d67e). Group by trace signature; check whether some group contains two determinant residues modulo the prime. For modulus four there is no such group at orders at most five; one group at order six contains a transitive tournament and the strongly connected board with outgoing row masks [40,17,35,6,13,26]. The latter has determinant
```text
1−8t³−9t⁴−12t⁵−4t⁶.
```
Here all j·c_j vanish mod 4 and c_4 is odd. For modulus eight, extend every order-eight representative by each of the 256 possible new vertex masks. Calculate the extended determinant modulo 8 with the scalar Schur complement
```text
D_ext = D_old · [1−t² vᵀ(I−tA)^(-1)u],  v=1−u.
```
There are 33,579 distinct determinant residues and 33,148 trace signatures at order nine, but each signature still has just one determinant residue modulo two. In particular the nine-vertex mod-eight collisions with transitivity from the earlier census hide only nonunits.

## Transitive inflation raises trace depth by precisely v_p(s)

Replace each vertex of A by a transitive tournament of size s, and orient all interblock arcs by A. Denote its matrix by L_s(A). The matrix determinant lemma gives, over integer formal power series,
```text
D_L_s(A)(t) = D_A((1+t)^s−1).
```
To see this, let T be the transitive internal adjacency. The diagonal block I−tT has determinant one. The interblock coupling factors through the all-ones column and row, reducing the determinant to D_A(t·1ᵀ(I−tT)^(-1)1). The coefficient 1ᵀT^j1 is binom(s,j+1) by counting increasing chains.

For a pair let Q=D_A/D_B. The logarithmic derivative of its inflated quotient is
```text
s(1+t)^(s−1) · (Q′/Q)((1+t)^s−1).
```
If the first list agrees to exact precision p^r (all differences divisible by p^r, but not all by p^(r+1)), then the inflated list agrees to exact precision p^(r+v_p(s)). Divide Q′/Q by p^r, reduce mod p, and note that substitution by (1+t)^s−1 is injective on F_p[[t]]: the substituted series has positive finite order, so the least nonzero term of any nonzero series survives. The other factor after division by s is a unit. The same substitution also preserves a difference of determinants modulo p.

Apply this to the six-vertex pair with s=2^(r−2): at every r≥2 there is a hidden unit by size 3·2^(r−1), with one strongly connected board and a transitive comparator. Its first hidden unit is at t^(2^r). This gives the upper bound 12 at modulus eight. The dyadic general minimum remains open here.

## The residual Jordan effect is explicit

For s=p^a write v=1 and take the cyclic basis v,Tv,…,T^(s−1)v for the internal block; cyclicity follows from T^(s−1)v≠0. Over F_p, the all-ones rank-one map v vᵀ kills all these basis vectors except the last, which it sends to v: the relevant numbers are binom(s,j+1). The inflated operator therefore advances one layer at a time and applies A on the last-to-first return. Its F_p[x]-module is obtained from the old F_p[y]-module by the inclusion y=x^s. In particular an old elementary divisor f(y)^d becomes f(x^s)^d=f(x)^(sd) for every monic irreducible f over F_p. This computes the full residual Jordan length change, not just the determinant or the trace.

## Exact replay

The order-nine pass enumerates approximately 1.76 million extensions; it checks the Schur complement against direct integer Newton identities on one witness for each determinant residue.

```js
const assert=(x,m)=>{if(!x)throw Error(m)};
function ext(T,mask){
 const n=T.length, U=T.slice();U.push(0);
 for(let i=0;i<n;i++) if(mask>>i&1)U[i]|=1<<n;else U[n]|=1<<i;
 return U;
}
function canon(T){
 const n=T.length, groups=Array.from({length:n},()=>[]);
 for(let i=0;i<n;i++) {let x=T[i],s=0;for(;x;x&=x-1)s++;groups[s].push(i);}
 const L=groups.flat(), end=[];let s=0;for(const g of groups){s+=g.length;for(let i=0;i<g.length;i++)end.push(s);}
 let min=Infinity;
 function rec(p,w){
  if(w>=min)return;
  if(p===n){min=w;return;}
  for(let k=p;k<end[p];k++){
   [L[k],L[p]]=[L[p],L[k]];
   let z=0;for(let i=0;i<p;i++)z=(z<<1)|(T[L[i]]>>L[p]&1);
   // Prefix is stored in the most significant bits of the eventual key.
   rec(p+1,w+z*2**((n*(n-1)-p*(p+1))/2));
   [L[k],L[p]]=[L[p],L[k]];
  }
 }
 rec(0,0);return min;
}
function poly(T){
 const n=T.length, M=Array.from({length:n},(_,i)=>Array.from({length:n},(_,j)=>+(i===j)));
 const tr=[0], C=[1];
 for(let k=1;k<=n;k++){
  for(let i=0;i<n;i++){
   const a=new Array(n).fill(0);
   for(let j=0;j<n;j++)if(M[i][j])for(let h=0;h<n;h++)if(T[j]>>h&1)a[h]+=M[i][j];
   M[i]=a;
  }
  tr.push(M.reduce((s,r,i)=>s+r[i],0));
  let z=0;for(let j=1;j<=k;j++)z+=tr[j]*C[k-j];
  assert(z%k===0,'Newton division');C.push(-z/k);
 }
 return C;
}
const v=(k,p)=>{let a=0;while(k%p===0){a++;k/=p;}return a;};
const blind=(C,p,r)=>C.slice(1).every((c,i)=>c%p**Math.max(r-v(i+1,p),0)===0);

function signature(C,m){
 const n=C.length-1, a=[0],norm=x=>(x%m+m)%m;
 for(let k=1;k<=2*n;k++){
  let z=k<=n?k*C[k]:0;
  for(let j=1;j<k&&j<=n;j++)z+=C[j]*a[k-j];
  a.push(norm(-z));
 }
 return a.slice(1).join(',');
}
const modP=(C,p)=>C.map(c=>(c%p+p)%p).join(',');
let bank=[[0]];const result=[];
for(let n=1;n<=8;n++){
 const moduli=[[2,2],[4,2],[8,2],[3,3],[9,3]], maps=moduli.map(()=>new Map());
 for(const U of bank){
  const C=poly(U);
  moduli.forEach(([m,p],i)=>{
   const k=signature(C,m),v=modP(C,p);
   let V=maps[i].get(k);if(!V){V=new Map();maps[i].set(k,V);}
   if(!V.has(v))V.set(v,{U,C});
  });
 }
 const hits=maps.map(m=>[...m.values()].filter(v=>v.size>1));
 result.push([n,...hits.map(v=>v.length)]);
 if(n===6)console.log([n,hits[1].map(v=>[...v.values()])]);
 if(n===8)break;
 const next=new Map();for(const T of bank)for(let m=0;m<1<<n;m++){const U=ext(T,m),b=canon(U);if(!next.has(b))next.set(b,U);}
 bank=[...next.values()];
}
assert(JSON.stringify(result)===JSON.stringify([[1,0,0,0,0,0],[2,0,0,0,0,0],[3,0,0,0,1,0],[4,1,0,0,1,0],[5,1,0,0,1,0],[6,1,1,0,1,0],[7,3,1,0,4,0],[8,5,3,0,24,0]]),'pair census');
console.log(result);

function extendDetBank(bank,mod){
 const n=bank[0].length,L=1<<n, all=new Map();
 const low=Array.from({length:L},(_,j)=>31-Math.clz32(j&-j));
 for(const A of bank){
  const C=poly(A).map(x=>(x%mod+mod)%mod);
  let P=Array.from({length:n},(_,i)=>Array.from({length:n},(_,j)=>+(i===j)));
  const b=[];
  for(let d=0;d<n;d++){
   const w=Array(n),mat=Array(n);
   for(let i=0;i<n;i++){
    w[i]=P.reduce((t,row)=>t+row[i],0)-P[i][i];
    mat[i]=Array.from({length:n},(_,j)=>P[i][j]+P[j][i]);
   }
   const arr=new Int32Array(L);
   for(let mask=1;mask<L;mask++){
    const j=low[mask],q=mask&(mask-1);let u=arr[q]+w[j];
    for(let k=q;k;k&=k-1)u-=mat[j][low[k]];
    arr[mask]=u;
   }
   b.push(arr);
   P=P.map(row=>Array.from({length:n},(_,j)=>row.reduce((s,x,i)=>s+x*(A[i]>>j&1),0)));
  }
  for(let mask=0;mask<L;mask++){
   const D=C.slice();D.push(0);
   for(let i=2;i<=n+1;i++){
    let z=D[i];
    for(let j=0;j<=i-2;j++)z-=C[j]*b[i-2-j][mask];
    D[i]=(z%mod+mod)%mod;
   }
   const k=D.join();
   if(!all.has(k)){
    const U=ext(A,mask);assert(poly(U).every((c,i)=>(c%mod+mod)%mod===D[i]),'Schur extension');
    all.set(k,U);
   }
  }
 }
 return all;
}
const dets=extendDetBank(bank,8), dymap=new Map();
for(const [key,U] of dets){
 const C=key.split(',').map(Number), s=signature(C,8), p=modP(C,2);
 const group=dymap.get(s)??new Map();if(!group.has(p))group.set(p,{U,C,exact:poly(U)});dymap.set(s,group);
}
const bad=[...dymap.values()].filter(g=>g.size>1);
assert(dets.size===33579&&dymap.size===33148&&!bad.length,'order-nine dyadic census');
console.log([dets.size,dymap.size,bad.length]);

const A=[40,17,35,6,13,26];
function blow(A,s){
 return Array.from({length:A.length*s},(_,i)=>Array.from({length:A.length*s},(_,j)=>(i/s>>0)===(j/s>>0)?+(i% s<j%s):+(A[i/s>>0]>>(j/s>>0)&1)));
}
function traceRead(M,k,q){
 let P=M, out=[];
 for(let j=1;j<=k;j++){
  out.push(P.reduce((s,row,i)=>s+row[i],0)%q);
  P=P.map(row=>Array.from({length:M.length},(_,i)=>row.reduce((s,v,a)=>s+v*M[a][i],0)%q));
 }return out;
}
for(let a=0;a<=3;a++){
 const s=2**a, m=2**(2+a),M=blow(A,s), T=traceRead(M,4*s,2*m);
 if(!T.every(v=>v%m===0)||!T.some(v=>v===m))throw Error('wrong exact trace depth');
}
console.log('verified strongly connected lift at sizes 6,12,24,48');

```
