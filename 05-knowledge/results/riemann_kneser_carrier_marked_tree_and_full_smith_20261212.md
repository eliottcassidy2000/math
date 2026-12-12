# The 35-line Kneser carrier has an exact marked tree law and full local groups

The [shortest Sylow–line witness](https://github.com/eliottcassidy2000/math/commit/d01055bfb9a0fdbe0ac38f5727176e35da180c84) contracts to KG(7,3). In the physical vertex star a contracted edge between two disjoint triples is marked by the unique omitted physical neighbor. Give one of those seven edge colors integer weight t≥0 (parallel copies), and give all other edges weight one. Then the exact weighted tree count is
```
τ(t) = 2^14 · 5^8 · (3+4t)^5 · (3+2t)^5.
```
The full local critical groups follow below. At t=1 the group is (Z/2)^14 ⊕ (Z/5)^13 ⊕ (Z/7)^5. This concerns the 35-vertex minimum carrier, not the larger doubled-triangle voltage cover.

## The marked color exposes a pair–triple incidence

Fix the marked item, leaving six items. The 20 triples avoiding the item are perfectly matched in the marked color by complementation R within the six. The 15 triples containing the item can instead be indexed by the other two elements. Replace each of the 20 triples by its six-set complement; the edges between the 20 and the 15 are now precisely pair inclusion. Write B for that inclusion matrix, with pair-degree four and triple-degree three. Its Gram is BBᵀ=3I+J, where J is adjacency of the Johnson graph on triples of six (pairwise overlap two).

Eliminate the pair side of the weighted Laplacian. Its Schur complement on the triples is
```
               S = 3I + t(I−R) − (3I+J)/4 .
```
For j=0,1,2,3 the Johnson eigenvalues are 9,3,−1,−3, with multiplicities 1,5,9,5. To see this without a spectral table, filter functions on triples by the spans of 1[U⊆T] for |U|=j. The successive quotients have eigenvalues 3(3−j)−j(4−j) by the one-element swap count. Their dimensions are the successive differences of 1,6,15,20: the singleton functions are independent by swapping one element in a vanishing sum, and if three pair coefficients sum to zero on every triple, subtracting two such equations differing at one vertex forces all pair coefficients equal and then zero. The size-three functions are coordinate indicators. On the same quotients R acts by (−1)^j, by expanding 1[U⊆Tᶜ] via inclusion-exclusion. Thus the eigenvalues of S on the four bands are 0,(3+4t)/2,5/2,3+2t. In particular S has nullity one even at t=0. A cofactor deleting one triple contributes 4^15 times the product of the 19 nonzero eigenvalues of S divided by 20. This gives the formula.

For a uniformly chosen unweighted spanning tree, the generating function for the number of edges of the marked color is τ(t)/τ(1). Hence that count is the sum of independent Bin(5,4/7) and Bin(5,2/5) variables. Different colors are not independent: exchangeability and the fixed total 34 give off-diagonal covariance −99/245.

## Full local groups

Put a_p=v_p(3+4t) and b_p=v_p(3+2t). In the table an exponent zero means a trivial cyclic factor.

| Prime | Primary group |
|---|---|
| 2, t odd | (Z/2)^14 |
| 2, t even | (Z/2)^6 ⊕ (Z/4)^4 |
| 3 | Z/3^a₃ ⊕ Z/3^b₃ ⊕ (Z/3^(a₃+b₃))^4 |
| 5 | (Z/5)^8 ⊕ (Z/5^a₅)^5 ⊕ (Z/5^b₅)^5 |
| p≥7 | (Z/p^aₚ)^5 ⊕ (Z/p^bₚ)^5 |

**Primes ≥5.** Elimination of the pair block is integral locally at every odd prime. At p≥7 the Johnson eigenvalue differences are units, so its four spectral projectors split the lattice. Only the two weighted factors can contribute torsion. At 5, the only Johnson collision is between the constant band and j=2. On their sum the kernel-orthogonal lattice (the zero-sum vectors) is acted on by 5/2, so this part of the torsion is killed by five. Its order is 5^8 by the tree formula after stripping the other two, integrally split bands.

**Prime 3.** Complementation R splits the local lattice into even and odd parts. The even part has eigenvalues 0 and 5/2 and contributes no 3-torsion. In the odd part write S=(3+2t)I−H, where H=BBᵀ/4 has eigenvalues 0 and d=3/2 with multiplicity five each. Its reduction mod 3 has rank four: use one representative per complementary pair; the 10×10 matrix for 4H has entry binom(|A∩B|,2)−binom(|A∩Bᶜ|,2). The replay checks its rank exactly.

For completeness, a lattice stable under an operator with eigenvalues 0,d and v₃(d)=1 lies between the sum of its two pure lattice intersections and that sum divided by d. The quotient identifies subspaces in the two pure residue lattices: it meets neither coordinate axis, since a pure vector in the lattice already belongs to the corresponding intersection. Lift paired bases of those subspaces. Each glued pair has a basis e₀,(e₀+e_d)/d, in which H has the triangular matrix with diagonal 0,d and unit off-diagonal −1. The unglued directions have the two scalar eigenvalues. Thus residue rank four gives four glued pairs, leaving one scalar of each type. On a glued pair S has a unit pivot and determinant (3+2t)(3+4t)/2: the two valuations add into one factor. This yields the stated group for every integer t, including t of arbitrarily deep congruence.

**Prime 2.** The tree formula forces total valuation 14 at every t. At odd t the reduced Laplacian has binary rank 20, so all 14 nonunit entries have depth one. At even t, reduction modulo 8 depends only on t mod 8. Exact unit elimination on its four even residue cases yields 24 units, six depth-one entries and four depth-two entries; there is no deeper factor. This gives a small exact certificate independent of the odd-prime splitting.

## Archive connections

- [Split congruence-order Smith profiles](https://github.com/eliottcassidy2000/math/commit/0f93586c77f0b65e4ad991950e17227895f24e6b) separate the rational eigenvalue picture from the integral seam. The four paired ternary pivots here are literal two-branch gluings.
- [Singer shadows and noisy Weil reads](https://github.com/eliottcassidy2000/math/commit/0ebf75e09b1b030654f5427769469f9d48979419) turn a marked bilinear pairing into a small uniform reference incidence. Here the omitted-neighbor mark exposes a different pair incidence whose Gram is readable directly.
- [Sparse Syracuse energy cancellations](https://github.com/eliottcassidy2000/math/commit/a1ff0df32565f0fbf921a024650a7366aee6c065) show why a leading norm does not identify local contributions. Here the same total binary order has different factors for odd and even t, while the ternary order pools two eigenvaluations on four glued pairs.

## Exact replay

The code checks the ternary rank, the binary residue classes and all predicted factors on weights t=0,…,64. The local arguments above prove the full statement, not merely this range.
```js
const masks=[];for(let i=0;i<7;i++)for(let j=i+1;j<7;j++)for(let k=j+1;k<7;k++)masks.push((1<<i)|(1<<j)|(1<<k));
function lap(t) {
 const n=masks.length,C=masks.map(()=>Array(n).fill(0n));
 for(let i=0;i<n;i++)for(let j=0;j<i;j++)if(!(masks[i]&masks[j])){
  const p=(masks[i]|masks[j])===63?t:1n;C[i][j]=C[j][i]=-p;C[i][i]+=p;C[j][j]+=p;
 }
 return C.slice(1).map(row=>row.slice(1));
}
function rank2(M){const p=new Map();for(const a of M){let x=a.reduce((s,z,j)=>s|((z&1n)<<BigInt(j)),0n);while(x){let i=x&-x;if(!p.has(i)){p.set(i,x);break;}x^=p.get(i);}}return p.size;}
function padic(M,p,e){
 const r=[],P=BigInt(p);let A=M.map(row=>row.slice()),mod=P**BigInt(e);
 while(A.length&&mod>1n){
  A=A.map(row=>row.map(x=>(x%mod+mod)%mod));let a=0;
  function inv(x){let r=mod,s=(x%mod+mod)%mod,u=0n,v=1n;while(s){const q=r/s;[r,s]=[s,r-q*s];[u,v]=[v,u-q*v];}if(r!==1n)throw Error("inverse");return(u%mod+mod)%mod;}
  for(;a<A.length;a++){
   let ii=-1,jj=-1;
   for(let i=a;i<A.length&&ii<0;i++)for(let j=a;j<A.length;j++)if(A[i][j]%P){ii=i;jj=j;break;}
   if(ii<0)break;
   [A[ii],A[a]]=[A[a],A[ii]];for(const row of A)[row[jj],row[a]]=[row[a],row[jj]];
   const q=inv(A[a][a]);
   for(let i=a+1;i<A.length;i++){
    const s=A[i][a]*q%mod;if(!s)continue;
    for(let j=a+1;j<A.length;j++)A[i][j]=(A[i][j]-s*A[a][j])%mod;
    A[i][a]=0n;
   }
  }
  r.push(a);A=A.slice(a).map(row=>row.slice(a).map(x=>x/P));mod/=P;
 }return r;
}const A3=Array.from({length:64},(_,i)=>i).filter(i=>i.toString(2).replace(/0/g,"").length===3), T3=A3.filter(a=>a<(63^a));
function count(x){let n=0;while(x){x&=x-1;n++;}return n;}
const K3=T3.map(a=>T3.map(b=>{
 const C=x=>{const z=count(a&x);return z===3?3:z===2?1:0;};
 return BigInt(C(b)-C(63^b));
}));
function det(M){
 const A=M.map(r=>r.slice()), n=A.length;let q=1n;
 for(let k=0;k<n-1;k++){
  const v=A[k][k]; if(v===0n)throw Error("zero pivot");
  for(let i=k+1;i<n;i++)for(let j=k+1;j<n;j++){const z=v*A[i][j]-A[i][k]*A[k][j];if(z%q)throw Error("Bareiss");A[i][j]=z/q;}
  q=v;
 }return A[n-1][n-1];
}
function v(n,p){let e=0;while(n%p===0n){n/=p;e++;}return e;}
function expected(t,p){
 let a=v(3n+4n*t,p),b=v(3n+2n*t,p),s=[];
 if(p===2n)s=t%2n?Array(14).fill(1):[...Array(6).fill(1),...Array(4).fill(2)];
 else if(p===3n){if(a)s=[a,b,...Array(4).fill(a+b)];}
 else{
  if(p===5n)s.push(...Array(8).fill(1));
  if(a)s.push(...Array(5).fill(a));if(b)s.push(...Array(5).fill(b));
 }
 return s.sort((u,v)=>u-v);
}
if(padic(K3,3,1)[0]!==4)throw Error("glued rank");
const primes=[];for(let p=2;p<=311;p++)if(primes.every(q=>p%q))primes.push(p);
for(let t=0n;t<=64n;t++){
 const L=lap(t),d=2n**14n*5n**8n*(3n+4n*t)**5n*(3n+2n*t)**5n;
 if(det(L)!==d)throw Error("tree polynomial");
 for(let p0 of primes){const p=BigInt(p0);if(d%p)continue;const s=expected(t,p);
   const a=padic(L,p,Math.max(...s)+1).flatMap((n,i)=>i?Array(n).fill(i):[]);
   if(String(s)!==String(a))throw Error([t,p,s,a]);
 }
}
```
