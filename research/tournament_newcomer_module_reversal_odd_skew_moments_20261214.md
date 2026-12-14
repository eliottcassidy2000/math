# Mixed newcomer contacts: the first spectral witness is an odd skew moment

In the [unsigned triple quotient](https://github.com/eliottcassidy2000/abstract-structures/commit/977c939f6bf3fc8a091db19ea893149531fcadac), reversing a module is safe because its outside contacts are uniform. The [change-of-size atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/rooted-size-change/README.md) asks what to retain when gluing one more vertex. A mixed newcomer can break the quotient, but its ordinary characteristic polynomial sometimes sees nothing, and sometimes first detects the reversal as late as degree seven.

## Exact test

Let A be the adjacency matrix of the old tournament (outgoing arcs index rows), S=A−Aᵀ, e the ones column, and x the binary column naming the old vertices the newcomer points to. Keep x fixed while replacing A by Aᵀ. Write f=det(I−zA) and R=(I−zA)^−1. The Schur complement for the newcomer gives the difference of reciprocal characteristic polynomials as
```
−z² f xᵀ(R−Rᵀ)(e−x) = −z² f xᵀ(R−Rᵀ)e.
```
The quadratic term in x vanishes since the difference is skew. This comparison is for the entire old tournament as one reversed module; the new vertex's contacts are not assumed uniform.

Over Q write K=(1+z/2)I−(z/2)S, G=K^−1. Since A+Aᵀ=eeᵀ−I, the actual inverse satisfies
```
R e = G e / (1−(z/2)eᵀ G e).
```
The expression for Rᵀ uses Gᵀ and the **same denominator** by transposition of the scalar. Put u=z/(2+z). The odd-power expansion gives
```
(G−Gᵀ)e = [2/(1+z/2)] Σ_{j≥0} u^(2j+1) S^(2j+1)e.
```
So the full spectra agree exactly when xᵀS^(2j+1)e=0 for every j. It suffices to use odd powers up to n−1 on an n-vertex old tournament: the characteristic polynomial of S has the parity of n, so Cayley–Hamilton expresses every later odd power in these earlier odd powers. If k is the first nonzero odd moment, the first unequal coefficient has degree k+2, and the difference coefficient there is −2^(1−k)·xᵀS^k e.

Thus the first possible discrepancy is the aggregate triangle test (degree three), but an agreement in that coefficient does not discard the contact orientation. For uniform contacts x=0 or e all the moments vanish. For a regular core Se=0 even mixed contacts are spectrally invisible. On the other hand, every mixed contact changes at least one *labeled* cyclic triple: take one old vertex in each contact class and reversing their arc switches that triple between cyclic and transitive. The ordinary spectrum is weaker than the unsigned triple deck.

## Small exact witnesses

Read the old arc bits in lexicographic pair order (i,j), i<j, least significant first, with a set bit meaning i→j. The contact mask's set bit i means new→i.
- Old size 3, arc mask 0, contact mask 2: nonregular old tournament and mixed contact, but identical entire polynomials.
- Old size 4, arc mask 4, contact mask 5: xᵀSe=0 and xᵀS³e=4. First difference is degree 5 with coefficient −1.
- Old size 6, arc mask 344, contact mask 27: xᵀSe=xᵀS³e=0 and xᵀS⁵e=−16. First difference is degree 7 with coefficient +1. Old size six is the smallest possible size to observe that delayed degree.

The replay exhausts the small old sizes 2–4 (1,096 cases) and directly checks the three displayed witnesses with exact integer coefficients. The proof explains the spectrum of a single finite marked extension, not absolute descent.

```js
function coeff(A){
 const n=A.length, I=Array.from({length:n},(_,i)=>Array.from({length:n},(_,j)=>BigInt(i===j)));
 let B=I,out=[1n];
 for(let k=1;k<=n;k++){
  const C=A.map(row=>row.map((_,j)=>row.reduce((s,e,i)=>s+e*B[i][j],0n)));
  const tr=C.reduce((s,row,i)=>s+row[i],0n);
  if(tr%BigInt(k))throw Error("nonintegral coefficient");
  const d=-tr/BigInt(k);out.push(d);C.forEach((r,i)=>r[i]+=d);B=C;
 }
 return out;
}
function run(n,mask,x){
 let j=0;const A=Array.from({length:n},()=>Array(n).fill(0n));
 for(let u=0;u<n;u++)for(let v=u+1;v<n;v++){A[u][v]=BigInt(mask>>j++&1);A[v][u]=1n-A[u][v];}
 const T=A.map((r,i)=>r.map((_,j)=>A[j][i]));
 const dot=(u,v)=>u.reduce((s,q,i)=>s+q*v[i],0n);
 const S=A.map((r,i)=>r.map((z,j)=>z-T[i][j]));
 const mark=Array.from({length:n},(_,i)=>BigInt(x>>i&1));
 const add=B=>[...B.map((r,i)=>[...r,1n-mark[i]]),[...mark,0n]];
 let v=Array(n).fill(1n),want=-1,lead=0n;
 for(let k=1;k<=n-1;k++){
  v=S.map(r=>dot(r,v));const t=dot(mark,v);
  if(k%2&&t){want=k+2;lead=-t/2n**BigInt(k-1);break;}
 }
 const f=coeff(add(A)),g=coeff(add(T)),j0=f.findIndex((a,j)=>a!==g[j]);
 if(j0!==want||j0>=0&&f[j0]-g[j0]!==lead)throw Error("contact law");
 return j0;
}
for(let n=2;n<=4;n++)for(let m=0;m<(1<<(n*(n-1)/2));m++)for(let x=0;x<(1<<n);x++)run(n,m,x);
if(run(3,0,2)!==-1||run(4,4,5)!==5||run(6,344,27)!==7)throw Error("benchmarks");
```
