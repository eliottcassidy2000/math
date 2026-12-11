# Exact two-adic adjacency Smith factors of the binary cubic norm graph

This extends [Neményi's Singer symmetrization](https://github.com/eliottcassidy2000/math/commit/ad4f991b61294dbdc660f9d57361108783aeb8d0) and [Erdős's local neighborhood calculation](https://github.com/eliottcassidy2000/math/commit/1e966d7467a3ea1e88d7c234567387285d7d4440). It concerns the adjacency matrix of the norm graph, not the affine read-lattice Smith quotient or the graph Laplacian.

Put Q=2^m, K=F_(Q³), H=ker Norm_(K/F_Q) and N=|H|=Q²+Q+1. Let V be the adjacency matrix on H, joining x,y when x+y∈H. Define numbers c_(m,j) by the (0,0) entry of the binary carry matrix power

    M(z)^m,     M(z) = [[3,z],[1,3z]].

For odd m the complete 2-primary Smith multiplicities of V are:

    exponent e appears  1_{e=1} + 2 Σ_(min(j,m−j)=e) c_(m,j)  times.

Thus the first five odd palettes give the following vectors (starting at exponent zero):

    m=1:   6, 1
    m=3:   54, 19
    m=5:   486, 271, 300
    m=7:   4374, 3403, 4158, 4578
    m=9:   39366, 39367, 52488, 62856, 68580

For even m, when the two Singer sheets overlap, the exact rank of V over F₂ is 2N/3−2·3^(m−1). No assertion about the higher even-m Smith factors is made here.

## The local valuation really is a carry count

The Singer trace-zero set A is the image of the nonzero trace-zero projective line under x↦x^(Q−1). The connection set is A ∪ A⁻¹, with overlap empty for odd m and the two nontrivial cube roots for even m. The Fourier character table of the cyclic group H is invertible over the unramified 2-adic extension containing the required Nth roots, since N is odd; so the valuation multiset of its eigenvalues is the integral 2-primary Smith multiset. Descent of these exponents from an unramified extension follows by reduction modulo every 2^j, or by extending an integral Smith form.

For a nontrivial H-character indexed by 1≤h<N, pull it back to K* via x↦x^(Q−1) as ρ=ω^(−h(Q−1)), with ω Teichmüller. Write α_h for the character sum on A. Orthogonality of the F_Q-additive characters on the trace-zero line gives α_h=G(ρ)/Q: the trace-zero sum on K* is (Q−1)α_h, and each of the Q−1 nonzero additive multipliers gives the same Gauss sum because ρ is trivial on F_Q*. By the binary case of [Stickelberger's valuation theorem, Theorem 2.1 here](https://www.impan.pl/shop/publication/transaction/download/product/82372#page=3),

    v₂(α_h) = s₂(h(Q−1)) − m,
    v₂(α_(−h)) = m − v₂(α_h).

The second equality also follows from the difference-set product α_h α_(−h)=Q. For odd m these valuations differ, so v₂(α_h+α_(−h)) is their smaller one, with no cancellation. The trivial adjacency eigenvalue is 2(Q+1), of valuation one.

To count the valuation distribution, write h(Q−1) in three base-Q digits. Their sum is exactly Q−1 or 2(Q−1). Binary complementation exchanges these cases and replaces j=v₂(α_h) by m−j. In the first case the sum of the three m-bit strings is (11…1)₂. The carry starts and ends at zero. At each bit, for input carry i and output carry o the three bits must have weight 1+2o−i. Counting those triples gives row coefficients 3,1 and 1,3. Mark each outgoing carry 1 with z. The binary digit total is m plus the number of outgoing carries, since the initial and final carries are zero. This is exactly M(z). In particular c_(m,0)=3^m and Σ_j c_(m,j)=(4^m+2^m)/2.

## The even-field parity repair is exactly countable

When m is even, let F=A∩A⁻¹. On each nontrivial character the two Singer sums cannot both be units (their product is Q). Unit characters on A are exactly the no-carry exponents: split the bits of Q−1 among the three digits a₀,a₁,a₂. Then h=1+a₁+(Q+1)a₂. Modulo three each bit has one assignment to each residue class of h's contribution, so the 3^m no-carry exponents are divided equally among the three classes. The inverse sheet gives a disjoint set of units with the same balance. The correction χ(F) reduces to 1 exactly on the 2N/3 characters nontrivial on the order-three subgroup. Thus the mod-two adjacency support is the symmetric difference of that set with the union of the two Singer unit sets. This gives 2N/3−2·3^(m−1), since their intersection has size 4·3^(m−1). The trivial adjacency eigenvalue is even and is not counted.

## The typical odd-palette factor

For a uniformly chosen Smith factor in odd m, the normalized deficit from m/2 satisfies

    (m/2 − e)/√m  ⇒  (√3/2)|Z|,    Z standard normal.

The dominant eigenvalue of M(e^t) is e^(t/2)[3 cosh(t/2)+sqrt(9 cosh²(t/2)−8)]. Its log is log 4+t/2+3t²/8+O(t³); the second eigenvalue stays separated near zero. The (0,0) matrix entry therefore gives a Gaussian limit for the number of carries, and folding j and m−j gives the stated half-normal deficit. The single trivial factor has asymptotically zero mass. This measure samples *factors*, not random vertices or random finite-precision sections.

## Exact replay

This checks integral factors for m=1,3 and the even-field mod-two ranks at m=2,4 by constructing the adjacency matrix directly, then prints the sequences from the carry transfer.

```js
const assert=require("node:assert/strict");
function histogram(m){
 let a=Array(m+1).fill(0),b=a.slice();a[0]=1;
 for(let i=0;i<m;i++){
  const p=Array(m+1).fill(0),q=p.slice();
  for(let j=0;j<=m;j++){p[j]+=3*a[j]+b[j];if(j<m)q[j+1]+=a[j]+3*b[j];}
  a=p;b=q;
 }
 const out=Array(Math.max(1,(m-1)>>1)+1).fill(0);out[1]=1;
 for(let j=0;j<m;j++)out[Math.min(j,m-j)]+=2*a[j];
 return out;
}
function actual(m,f,M){
 const Q=2**m,K=Q**3,N=Q*Q+Q+1;
 function mul(x,y){let a=0;while(y){if(y&1)a^=x;y>>>=1;x<<=1;if(x&K)x^=f;}return a;}
 let b=1;for(let i=0;i<Q-1;i++)b=mul(b,2);
 const h=[];for(let i=0,x=1;i<N;i++,x=mul(x,b))h.push(x);
 const H=new Set(h);assert.equal(H.size,N);
 let rows=Array.from({length:N},(_,i)=>Uint8Array.from({length:N},(_,j)=>Number(H.has(h[(j-i+N)%N]^1))));
 const counts=[];
 for(;M>1;M/=2){
  const piv=[],left=[];
  function reduce(a){for(const [j,b] of piv){const c=a[j];if(c)for(let w=0;w<N;w++)a[w]=(a[w]+(M-c)*b[w])%M;}}
  for(const a of rows){
   reduce(a);const j=a.findIndex(v=>v%2);
   if(j<0){if(a.some(Boolean))left.push(a);continue;}
   let k=1;while(k*a[j]%M!==1)k+=2;
   for(let w=0;w<N;w++)a[w]=k*a[w]%M;piv.push([j,a]);
  }
  counts.push(piv.length);rows=left.map(a=>{reduce(a);assert(a.every(x=>x%2===0));return a.map(x=>x/2);});
 }
 return counts;
}
for(const [m,f] of [[1,11],[3,529]]){
 const a=actual(m,f,8);assert.deepEqual(a.slice(0,2),histogram(m));assert.equal(a[2],0);
}
for(const [m,f] of [[2,67],[4,4179]]){
 const Q=2**m,N=Q*Q+Q+1;assert.equal(actual(m,f,2)[0],2*N/3-2*3**(m-1));
}
console.log([1,3,5,7,9].map(histogram));
```
