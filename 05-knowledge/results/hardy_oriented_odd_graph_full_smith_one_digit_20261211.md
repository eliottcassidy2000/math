# The full Smith group of an oriented odd-graph lift drops exactly one binary digit

The [binary rank calculation](hardy_oriented_odd_graph_lift_exact_binary_rank_20261211.md) leaves open whether the larger oriented odd-graph lifts have higher two-primary factors. There is a full answer. The finite Smith group of the lift is the image of multiplication by two in the base Smith group. Thus every even base order is divided by two **once**, not deleted wholesale, and the odd part is unchanged.

Let G_k be the cokernel of adjacency of the odd graph on k-subsets of an ordered (2k+1)-set; write M for the signed completed-frame two-sheet lift. For even k this is undirected; the same oriented adjacency definition for odd k is directed. Put m=binom(2k+1,k) and b=binom(2k,k). Then
```
coker(M) ≅ Z^(m−b) ⊕ 2G_k.
```
Equivalently, put μ_j=binom(2k+1,j)−binom(2k+1,j−1) for 0≤j≤k (with the negative index zero). In addition to the m−b free copies, the cyclic factors have orders
```
(k+1−j) / gcd(2,k+1−j), repeated μ_j times.
```
Orders one can be omitted. This is a diagonal presentation, not necessarily ordered by divisibility. For instance, at k=4 the finite part is (Z/2)^8⊕(Z/3)^27⊕Z/5; at k=6 it has 208 order-two factors; at k=8 it has sixteen order-four factors as well as order-two factors. No number of higher binary digits is lost by replacing the signed rule with this one exact group operation.

## Integral gluing rather than a rational sheet split

Write P,N for the plus and minus edge matrices, so A=P+N is the unsigned base adjacency and S=P−N the signed operator. The full matrix is [P N; N P]. Replace an input pair by (v,u+v) and replace the second output by second minus first. With columns ordered (v,u), the resulting integral presentation is [A N; 0 S].

As shown by the exterior model, S is primitive of rank b: it is a signed complement after multiplication by the primitive slot sum u. Its image is therefore a saturated direct summand. The projection of the triangular presentation onto coker S gives an exact sequence with kernel
```
Z^m / (A Z^m + N ker_Z S).
```
Indeed any vector with second coordinate in im S can be reduced to second coordinate zero, and the relations with second coordinate already zero are exactly those displayed. The quotient coker S is free of rank m−b, so this gives the free part and a finite kernel (A is invertible over Q).

For integral x∈ker S, one has Nx=Ax/2. Since S is primitive and A≡S mod 2, the reductions of ker_Z S are **all** of ker_F₂ A, not merely a subspace of the same support. As A is rationally invertible, the map x mod 2 ↦ [Ax/2] identifies ker_F₂ A with G_k[2]: if Ax/2 lies in A Z^m then x is even, and any doubled-zero class [y] satisfies 2y=Ax for some x. Thus N ker S maps onto exactly G_k[2], and the finite kernel is G_k/G_k[2]≅2G_k. In the original sheets the coordinate-sum map into the base cokernel realizes this identification on torsion: in the triangular coordinates its value on a representative (a,0) is [2a].

Finally complement the column k-subset of A to turn it into the inclusion matrix from k-subsets to (k+1)-subsets on 2k+1 slots. [Wilson's integral diagonal form](https://doi.org/10.1016/S0195-6698(13)80046-7), also proved in [Ghorbani et al., Corollary 3](https://arxiv.org/pdf/0709.3144#page=10), gives the base entries k+1−j with multiplicity μ_j. Applying G↦2G produces the claimed diagonal. The rank change counts precisely the base entries of valuation *one*, not the rank of the whole subgroup of doubled-zero classes. The two-sheet alignment is still part of the construction.

## Replay

Literal sheet matrices with 16 local spectrum comparisons at primes 2,3,5,7 through k=4, including the directed odd k cases.

```js
const v = (x,p) => {
 if(x===0n) return Infinity;
 let n=0; while(x%p===0n){x/=p;n++;}return n;
};
const mod=(x,m)=>(x%m+m)%m;
function inv(a,b){
 let r=a,s=b,x=1n,y=0n;
 while(s){const q=r/s;[r,s]=[s,r-q*s];[x,y]=[y,x-q*y];}
 if(r!==1n)throw Error("nonunit");return mod(x,b);
}
function smith(A,p,E){
 const m=p**BigInt(E),N=A.length;
 A=A.map(r=>r.map(x=>mod(x,m)));const out=[];
 for(let k=0;k<N;k++){
  let b=Infinity,I=-1,J=-1;
  for(let i=k;i<N;i++)for(let j=k;j<N;j++){
   const z=v(A[i][j],p);if(z<b){b=z;I=i;J=j;}
  }
  if(!isFinite(b))return out.concat(Array(N-k).fill(Infinity));
  [A[k],A[I]]=[A[I],A[k]];
  for(const r of A)[r[k],r[J]]=[r[J],r[k]];
  const g=p**BigInt(b), ginv=inv(A[k][k]/g,m/g);
  for(let i=k+1;i<N;i++){
   const c=mod((A[i][k]/g)*ginv,m/g);
   for(let j=k+1;j<N;j++)A[i][j]=mod(A[i][j]-c*A[k][j],m);
   A[i][k]=0n;
  }
  out.push(b);
 }
 return out;
}
function chart(k){
 const n=2*k+1,N=1<<n,list=[];
 for(let i=0;i<N;i++){let x=i,c=0;while(x){x&=x-1;c++;}if(c===k)list.push(i);}
 const index=new Map(list.map((m,i)=>[m,i])), A=[],F=[];
 for(const a of list){
  const comp=N-1-a;
  let ax=0n,px=0n,nx=0n;
  for(let all=comp;all;all&=all-1){
   const z=all&-all,b=comp^z,j=index.get(b);
   let parity=0;for(let i=0;i<n;i++)if(a>>i&1){for(let h=0;h<i;h++)parity^=b>>h&1;}
   for(let i=0;i<n;i++)if((a|b)>>i&1)parity^=+(1<<i>z);
   ax|=1n<<BigInt(j);if(parity)nx|=1n<<BigInt(j);else px|=1n<<BigInt(j);
  }
  A.push(ax);F.push([px,nx]);
 }
 const m=BigInt(list.length),L=F.map(([p,n])=>p|(n<<m)).concat(F.map(([p,n])=>n|(p<<m)));
 const rows=L.map(x=>Array.from({length:L.length},(_,i)=>(x>>BigInt(i))&1n)); return rows;
}
function choose(n,k){let v=1;for(let i=1;i<=k;i++)v=v*(n+1-i)/i;return v;}
let checks=0;
for(let k=1;k<=4;k++){
 const A=chart(k), w=2*k+1, zeros=choose(w,k)-choose(2*k,k);
 const ins=[];
 for(let i=0;i<=k;i++){
  const m=BigInt(k+1-i),v=m%2n?m:m/2n;
  for(let j=0;j<choose(w,i)-(i?choose(w,i-1):0);j++)ins.push(v);
 }
 for(const p of [2n,3n,5n,7n]){
  const want=ins.map(m=>v(m,p)).filter(e=>e>0).sort((a,b)=>a-b);
  const raw=smith(A,p,5), got=raw.filter(e=>Number.isFinite(e)&&e>0);
  if(String(want)!==String(got)||raw.filter(e=>!Number.isFinite(e)).length!==zeros)throw Error("full list");
  checks++;
 }
}
console.log({checks});
```
