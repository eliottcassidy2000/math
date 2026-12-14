# A single Gilbreath forecast lag has full Hankel rank at rational bias

**Scope.** These are exact finite observation costs of an iid input model, not prime-gap statements. Let the inputs be iid in {0,1,2}, with all three probabilities positive, and let Y be the left edge of successive absolute differences. Write b = 1−2 P(X=2 | X even). For s=2^r and N=2s let f(n) be the probability of height two at time n+s conditional on n initial zero observations. For every rational b in (−1,1) other than 0, the N by N Hankel matrix [f(i+j)] for 0≤i,j<N has exact rank N. Thus a finite hidden-state model needs at least N states to match even this one forecast lag on the finite range 0≤n≤2N−2. That is a finite rectangular certificate, not just an infinite-period argument.

[Neményi's zero-run read](https://github.com/eliottcassidy2000/math/commit/b41e23e5f524e286ca9b9f4b5fcbec93c56c6ec8) supplies the formula; [Euler's concurrent atlas proof](https://github.com/eliottcassidy2000/abstract-structures/commit/28cbf937a93880d4e86cf165e3ef1a29ba878775) gives the same state lower bound using a **bank** of lags. The new step is to prove that a **single** lag already contains every Fourier mode, and that over negative irrational biases this stronger assertion can fail. The state lower bound concerns exact prediction; at large s the whole height-two forecast has exponentially small amplitude.

## Proof

Put h(j)=2^popcount(j) for 0≤j<s. Apart from the positive factor P(X even)^(s+1)/2, f is 1−b^K with K(j)=h(j)+1 and K(j+s)=h(j). It is N-periodic. Reversing columns modulo N turns its Hankel matrix into a circulant; full rank is equivalent to none of the N Fourier coefficients vanishing. The mean is strictly positive. At a primitive Nth root, the nonconstant part is (b−1) times the polynomial P(z)=Σ_{j<s} b^h(j) z^j. For rational b, its nonzero constant term and degree less than s beat the cyclotomic minimal polynomial z^s+1.

Now take a root of order 2^k with 1≤k≤r. Here z^s=1 and the transform is −(1+b)P(z) up to the positive common factor. Fold P modulo z^(2^k)−1; the coefficient at residue j is C_j=Σ_{0≤u<2^(r−k)} b^[h(j)·2^popcount(u)]. At z of order 2^k its value is governed by the differences C_j−C_(j+2^(k−1)), for 0≤j<2^(k−1). In particular the coefficient at j=0 is
```
Q_m(b) = Σ_{w=0}^m binom(m,w) [b^(2^w) − b^(2^(w+1))],   m=r−k.
```
This polynomial has lowest term b and highest term −b^(2^(m+1)). After removing b, it has constant 1 and leading coefficient −1. The rational-root theorem leaves only ±1 as possible rational roots of Q_m(b)/b. Thus for eligible rational b the difference polynomial is nonzero, has degree below 2^(k−1), and cannot vanish at any primitive root of this order.

For an arbitrary d-state model, with zero matrix Q, forgotten-observation transition M, height-two matrix R and initial row pi, f(i+j)=pi (Q/a)^i (Q/a)^j M^s R 1, where a=P(X=0). This factors the N by N matrix through dimension d. A periodic counter of N phases gives the matching size for this conditioned scalar forecast on all n; it does not realize the unconditioned process.

## Negative irrational bias really can lose a lower mode

At r=4, k=1, the alternating coefficient vanishes precisely when Q_3(b)=b+2b²−2b⁸−b¹⁶ vanishes in (−1,0). Its signs at −15/16, −3/4, −1/2 are respectively negative, positive, negative. There are therefore at least two distinct negative irrational biases at which the single-lag rank is at most 31. This does not contradict the bank's phase decoder, which works at every real nonzero bias.

## Atlas transfer and audit

The [maximum-symbol ancestry card](https://github.com/eliottcassidy2000/abstract-structures/commit/90ad63ed54a83c21fe30e900de4178decedf39a8) gives the identical result at any integer cap H≥2 for iid inputs in [0,H]. Replace the gate by the event that the suffix lies in {0,H}, take b=1−2 P(X=H | X∈{0,H}), and read height H. The scalar gate factor changes but not the rank. This is not a statement that actual prime cones have iid input.

The Node.js replay below validates the Pascal counts and 35 full-rank certificates over F_1000003 for five rational biases and r=0,...,6. Its nonzero modular determinants certify the corresponding exact rational ranks. It also checks the independent 26,604 archive link by trial division.

```js
// Node.js; exact finite-field rank certificates and the independent archive check.
const P=1000003;
const mod=x=>(x%P+P)%P;
function pow(a,n){let v=1;while(n){if(n%2)v=mod(v*a);a=mod(a*a); n=Math.floor(n/2);}return v;}
function pop(x){let z=0;while(x){x&=x-1;z++;}return z;}
function rank(a){
 let d=0;
 for(let j=0;j<a.length;j++){
  let u=d;while(u<a.length&&!a[u][j])u++;
  if(u===a.length)continue;
  [a[d],a[u]]=[a[u],a[d]];
  const inv=pow(a[d][j],P-2);
  for(let i=d+1;i<a.length;i++){
   const c=mod(a[i][j]*inv);
   for(let k=j;k<a.length;k++)a[i][k]=mod(a[i][k]-c*a[d][k]);
  }
  d++;
 }return d;
}
let cases=0;
for (const [num,den] of [[1,2],[-1,2],[1,3],[-2,3],[2,5]]){
 const b=mod(num*pow(den,P-2));
 for(let r=0;r<=6;r++){
  const s=2**r,N=2*s,f=[];
  for(let n=0;n<N;n++){
   let k=0;for(let j=0;j<=s;j++)if((j&(n+s))===j)k++;
   if(k!==2**pop(n%s)+(n<s?1:0))throw Error("Pascal count");
   f.push(mod(1-pow(b,k)));
  }
  const H=Array.from({length:N},(_,i)=>Array.from({length:N},(_,j)=>f[(i+j)%N]));
  if(rank(H)!==N)throw Error(`rank check failed: ${num}/${den}, r=${r}`);
  cases++;
 }
}
const n=26604,v=n*n+1;
if(v!==707772817)throw Error("archival value");
for(let d=2;d*d<=v;d++)if(v%d===0)throw Error("not prime");
console.log(cases+" full-rank modular certificates, and archive prime "+v);
```

## At lag 16 the exceptional ranks are exactly 31

[The independent full-rank proof for nonunits](https://github.com/eliottcassidy2000/math/commit/34f8cb22b48a37897eadd3bfe1cc68be169a931f) makes the natural next question what actually happens at an algebraic unit. [A concurrent calculation](https://github.com/eliottcassidy2000/math/commit/1a466822085b6a0640993ebb94416666fe02a8a4) likewise identifies the alternating-mode zeros. The loss is exactly one dimension at each of these two biases, as follows.

There are exactly two roots in (−1,0): substituting b=−x gives −x+2x²−2x⁸−x¹⁶ with two sign changes, and the three exact signs above already force two. Let b be either root. Its monic minimal polynomial divides the monic polynomial b¹⁵+2b⁷−2b−1, the negative of Q_3(b)/b. This reduces to X¹⁵+1 modulo 2, which is squarefree (its derivative is X¹⁴ and the constant term is 1). Hence the minimal polynomial has odd discriminant and Q(b) is unramified at 2. Every nontrivial subfield of a dyadic cyclotomic field is totally ramified at 2, so its intersection with Q(b) is trivial. The dyadic cyclotomic fields are Galois, so the dyadic cyclotomic polynomials keep their degrees over Q(b).

Now for the orders 4, 8, 16 the folded difference coefficient is respectively Q_2(b)=b+b²−b⁴−b⁸, Q_1(b)=b−b⁴, and Q_0(b)=b−b². All are strictly negative for −1<b<0. At order 32 the primitive proof above works over Q(b) because z¹⁶+1 remains irreducible there. The trivial mode is positive. Thus only the order-two Fourier mode vanishes: the exact real Hankel rank is 31 at both biases, while the period stays 32. Rank 31 concerns a linear representation. It is not a claim that a 31-state nonnegative model exists. [Separate positive-model obstruction](https://github.com/eliottcassidy2000/math/commit/303b10601f66e9707e6f0947dd69845c89025ca0).
