# The wild twin-return Smith law has two different geometric tails

2026-12-12. [Nemenyi's all-order reduction](nemenyi_wild_twin_matching_smith_all_orders_20261212.md) and [Lagrange's independent reduction](lagrange_wild_twin_return_smith_all_orders_20261212.md) identify the nonunit part of the checkerboard-fixed wild twin return with a Haar alternating form of size m−1, shifted by three, where m is the number of missing pairs. Here is a finite-dimensional formula for the whole random Smith profile and a product law for its total excess. The tail exponent is **1 for odd m and 3 for even m**. This is for odd 2-adic weights, not a sampling law on the finite sign palette.

## Entire profile by successive binary ranks

Work more generally over a discrete valuation ring with q-element residue field, and let an independent Haar alternating form have dimension d=2s+ε, ε∈{0,1}. Almost surely there are s finite pairs of Smith slots and ε zeros. Each of the following steps is exact:
1. At current dimension d, draw the rank 2r of a uniform alternating d×d matrix over F_q. Record r paired slots at the current exponent.
2. Replace d by d−2r and increase the exponent by one. The residual alternating form is fresh Haar conditioned on that dimension. Stop at dimension 0 or 1.

The rank-2r probability is
```
 N(d,r)/q^binom(d,2),
 N(d,r) = [d choose 2r]_q q^(r(r−1)) ∏_(i=1)^r (q^(2i−1)−1).
```
To count, choose the radical and a nondegenerate alternating form on its quotient; the latter is one GL/Sp orbit, giving the product. To justify the independent residual step, condition on the whole first digit, choose a lift of a basis splitting its nonsingular part, and eliminate that unit block by integral congruence. Before elimination the lower diagonal block is Haar in the zero-mod-uniformizer affine ball independently of the other blocks' higher digits. The Schur correction translates this ball for each fixed choice of the other blocks. Dividing by the uniformizer gives the stated fresh Haar. A principal maximal Pfaffian is a nonzero polynomial, so the generic rank is attained with probability one. This gives the rank chain without a limiting-in-d approximation. See also [Bhargava–Kane–Lenstra–Poonen–Rains](https://math.mit.edu/~poonen/papers/rst_distribution.pdf) for the broader Haar alternating-matrix setting.

## Sum of the paired exponents: an independent-geometric law

Let V be the sum of the s exponents, taking **one** from each finite Smith pair. Put Q=q⁻¹. Then
```
 E[t^V] = ∏_(i=1)^s (1−Q^(2i+2ε−1))/(1−t Q^(2i+2ε−1)).
```
Thus V is distributed as a sum of independent zero-based geometric variables with ratios (Q^{1+2\epsilon},Q^{3+2\epsilon},\ldots). The individual ordered exponents are not asserted independent; their joint distribution is the rank chain above.

For the derivation, let F_s(t) be the generating function at fixed ε. If the first digit leaves j pairs, the accumulated cost is j and the rest is fresh at dimension 2j+ε. Thus (F_s=\sum_{j=0}^s p_{s,j}t^jF_j). The coefficients of this equation are determined inductively since the term with j=s contains the positive power t^s for s>0. Set (z=tQ^{1+2\epsilon}) and (u=Q^2). Substitution of the rank count reduces the proposed product solution to
```
 1/(z;u)_s = Σ_(j=0)^s [s choose j]_u u^(j(j−1)) z^j/(z;u)_j.
```
For completeness multiply by (z;u)_s and expand the remaining factors using the finite q-binomial theorem. The coefficient of z^k for k>0 is [s choose k]_u u^(k(k−1)) times (u^(−(k−1));u)_k, which vanishes because one of its factors is 1−1. The constant coefficient is one.

## Dyadic consequences for the marked tournament family

Take q=2 and d=m−1 from the wild twin reduction. The excess above the three-power shift is V, and the torsion order of the cokernel is exactly 2^(2(3s+V)), disregarding free zero slots and unit slots. In particular the **minimal total shift** has probability
```
 P(V=0)= ∏_(i=1)^s (1−2^(−(2i+2ε−1))).
```
For s≥1, with γ=1+2ε, the large-excess tail satisfies
```
 P(V≥r) ∼ 2^(−γr) · ∏_(i=2)^s
              (1−2^(−(2i+2ε−1)))/(1−2^(−2(i−1))).
```
Indeed split off the first geometric. For the remaining sum Y, (E[2^{\gamma Y}]) is precisely the displayed finite product, and the probability conditional on Y divided by (2^{-\gamma r}) tends monotonically to (2^{\gamma Y}). Thus at odd m (even d) the exponent is 1 and at even m (odd d) it is 3. This tail is different from the probability that **all** the residual slots have been delayed by r: that latter event measures the minimum slot and has exponent binom(m−1,2) from the original note. The distinction is between a joint first-digit test and the total torsion left after all digits.

## Replay

33,866 literal binary matrices check the first-step rank counts; 624 generating-function coefficients check the Markov recursion against the product over three residue-field sizes, using exact modular rational arithmetic.

```js
const choose=(n,k,q)=>{let z=1n;for(let i=0;i<k;i++)z*=q**BigInt(n-i)-1n;for(let i=1;i<=k;i++)z/=q**BigInt(i)-1n;return z;};
const counts=(d,r,q)=>choose(d,2*r,q)*q**BigInt(r*(r-1))*Array.from({length:r},(_,j)=>q**BigInt(2*j+1)-1n).reduce((s,v)=>s*v,1n);
let ranks=0,coefficients=0;
for(let d=2;d<=6;d++){
 const pairs=[];for(let i=0;i<d;i++)for(let j=i+1;j<d;j++)pairs.push([i,j]);
 const H=Array(Math.floor(d/2)+1).fill(0n);
 for(let v=0;v<2**pairs.length;v++){
  const A=Array(d).fill(0);for(let k=0;k<pairs.length;k++)if(v>>k&1){const [i,j]=pairs[k];A[i]|=1<<j;A[j]|=1<<i;}
  let r=0;for(let j=0;j<d;j++){let i=r;while(i<d&&!(A[i]>>j&1))i++;if(i===d)continue;[A[i],A[r]]=[A[r],A[i]];for(let l=r+1;l<d;l++)if(A[l]>>j&1)A[l]^=A[r];r++;}
  H[r/2]++;ranks++;
 }
 if(H.some((x,r)=>x!==counts(d,r,2n)))throw Error(d);
}
const M=1000000007n,pow=(a,b)=>{let t=1n;for(;b;b>>=1n,a=a*a%M)if(b&1n)t=t*a%M;return t;};
const inv=a=>pow(a%M,M-2n),K=15;
for(const q of [2n,3n,5n]){
 const F=[[1n,...Array(K).fill(0n)],[1n,...Array(K).fill(0n)]];
 for(let d=2;d<=14;d++){
  const s=d>>1,e=d&1,S=Array(K+1).fill(0n);
  for(let v=0;v<=K;v++)for(let r=0;r<=s;r++){
   const lag=s-r;if(lag>v)continue;
   const p=counts(d,r,q)%M*inv(pow(q,BigInt(d*(d-1)/2)))%M;
   S[v]=(S[v]+p*(r===0?S[v-lag]:F[d-2*r][v-lag]))%M;
  }
  F[d]=S;
  let H=[1n,...Array(K).fill(0n)];
  for(let j=1;j<=s;j++){
   const x=inv(pow(q,BigInt(2*j+2*e-1))),G=Array(K+1).fill(0n);
   for(let v=0;v<=K;v++)G[v]=((1n-x+M)*H[v]+(v?x*G[v-1]:0n))%M;
   H=G;
  }
  for(let v=0;v<=K;v++){if(S[v]!==H[v])throw Error([String(q),d,v]);coefficients++;}
 }
}
console.log({ranks,coefficients});
```
