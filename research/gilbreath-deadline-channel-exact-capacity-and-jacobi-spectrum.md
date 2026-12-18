# Exact information capacity of the deadline seam

[Euler's variation formula](https://github.com/eliottcassidy2000/math/blob/be535d10d5f49c57e21349cbb2db912ea2471ca0/research/gilbreath-deadline-seam-variation-information-contraction.md) bounds the influence of the deadline from the common suffix mass, while [the feasibility rank](gilbreath-expiry-cut-rank-and-structured-wall-covariance.md) counts every distinct deadline. The same nested channel has an exact information capacity **and** a tridiagonal inverse for its squared canonical-correlation spectrum.

Fix a hidden state at a cut. Write q_i for the common safe-suffix law's probability of first mark at or before the i-th deadline, and merge duplicate positive q_i. Assume 0=q_0<q_1<⋯<q_m. Set r_j=q_j−q_(j−1). Label the first-mark interval by j. This is sufficient for the deadline: conditional on the interval, the detailed suffix law is independent of the chosen deadline. The finite channel is therefore exactly
```
P(j | i) = r_j/q_i for j≤i, and 0 otherwise.
```
All logarithms below are natural.

## Exact capacity and optimal input law

Put f(q)=q log q, with f(0)=0, and define secant slopes s_j=[f(q_j)−f(q_(j−1))]/r_j. Define
```
 Z = sum_j r_j exp(−s_j).
 C = log Z.
 Q_j = r_j exp(−s_j)/Z.
 R_j = Q_j/r_j,  R_(m+1)=0.
 pi_i = q_i(R_i−R_(i+1)).
```
Then **C is the channel capacity and pi is its unique maximizing input prior**. Convexity of q log q makes R_j strictly decreasing, so pi is positive. Its sum is one by telescoping, and its output marginal is Q: summing pi_i/q_i over i≥j telescopes to R_j. For every i,
```
 KL(P(·|i) || Q)
  = log Z − log q_i + q_i^(-1) sum_(j≤i) r_j s_j
  = log Z.
```
For any other prior and its output Q', averaging these equal divergences gives I+KL(Q'||Q)=log Z. This proves optimality; equality requires Q'=Q, and the triangular channel then identifies pi uniquely. There is no numerical maximization over priors.

In particular if ρ=q_1/q_m is the largest common fraction from the variation calculation, the sharper rank-independent bound is
```
 C ≤ log(1 + log(1/ρ)/e).
```
The first summand in Z is exactly one. For j≥2, the slope s_j averages 1+log x over its bin; Jensen bounds r_j exp(−s_j) by ∫_(q_(j−1))^(q_j) dx/(e x). The upper bound is sharp as a supremum over arbitrarily fine subdivisions of a fixed [q_1,q_m], by Riemann sums. Hence this channel can have arbitrarily high seam rank at fixed ρ while its capacity stays bounded. For any actual prior at a fixed hidden state the same C is an upper bound on all information carried by that deadline. If the hidden state is not revealed, adjoin it to the suffix and add at most its entropy as in Euler's inequality.

## Exactly tridiagonal inverse for the correlation spectrum

Now use any strictly positive deadline prior pi, not necessarily optimal. Let R_j=Σ_(i≥j) pi_i/q_i and η_j=r_j R_j. The normalized cross-probability matrix has entries
```
 M_ij = a_i b_j [j≤i],    a_i=sqrt(pi_i)/q_i,    b_j=sqrt(r_j/R_j).
```
Its top singular value is one (the constants); the remaining singular values give the correlations of the optimal orthogonal deadline and suffix contrasts. More formally this matrix represents conditional expectation in orthonormal indicator bases. The detailed suffix has only additional zero modes because the interval label is sufficient. Since the inverse of the lower-triangular all-ones matrix is first difference, the inverse of K=M M^T is a Jacobi tridiagonal:
```
 (K^(-1))_ii    = (b_i^(-2)+[i<m] b_(i+1)^(-2))/a_i²,
 (K^(-1))_i,i+1 = −1/(a_i a_(i+1) b_(i+1)²).
```
This reduces the full squared-correlation spectrum to a one-dimensional continuant; determinant recurrence and Sturm counts use only the named diagonal and adjacent edges. In particular the product of all nonconstant squared correlations is ∏ a_i² b_i², because the constant eigenvalue is one. Even for this highly overlapping channel the spectrum is not a count of deadlines and not determined by ρ alone.

## Numerical checks (not used for the proof)

```js
function check(q){
 const m=q.length,r=q.map((x,i)=>x-(q[i-1]??0)),f=x=>x>0?x*Math.log(x):0;
 const s=q.map((x,i)=>(f(x)-f(q[i-1]??0))/r[i]);
 const Z=r.reduce((z,d,i)=>z+d*Math.exp(-s[i]),0),C=Math.log(Z);
 const eta=r.map((d,i)=>d*Math.exp(-s[i])/Z),R=eta.map((d,i)=>d/r[i]);
 const pi=q.map((d,i)=>d*(R[i]-(R[i+1]??0)));
 if(pi.some(p=>p<=0)||Math.abs(pi.reduce((x,y)=>x+y,0)-1)>1e-9)throw Error("prior");
 const J=Array.from({length:m},(_,i)=>Array.from({length:m},(_,j)=>j<=i?Math.sqrt(pi[i])*r[j]/(q[i]*Math.sqrt(eta[j])):0));
 for(let i=0;i<m;i++){
  let d=0;for(let j=0;j<=i;j++){let b=r[j]/q[i];d+=b*Math.log(b/eta[j]);}
  if(Math.abs(d-C)>1e-9)throw Error("equal rows");
  for(let k=0;k<m;k++){
   const u=(i===k?1:0)-(i===k+1?1:0);
   const x=Math.sqrt(eta[i])/r[i]*(J[i][k]-(i?Math.sqrt(pi[i])*q[i-1]/(q[i]*Math.sqrt(pi[i-1]))*J[i-1][k]:0));
   const target=i===k?Math.sqrt(pi[i])/q[i]:0;
   if(Math.abs(x-target)>1e-9)throw Error("bidiagonal");
  }
 }
 if(C>Math.log(1+Math.log(q.at(-1)/q[0])/Math.E)+1e-9)throw Error("upper bound");
 return C;
}
for(let m=2;m<=70;m++)check(Array.from({length:m},(_,i)=>Math.exp(-4+4*i/(m-1))));
let a=check([.9,1]),b=check([.01,.1,1]);
if(a<=0||b<=a)throw Error("examples");
```

This is an exact information-geometric description of a provided synthetic suffix law. It imposes no probability model on actual prime heights.
