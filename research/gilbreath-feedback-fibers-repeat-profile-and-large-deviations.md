# The finite-feedback norm fiber: independent repeat correction and logarithmic tails

[Exact norm factorization](https://github.com/eliottcassidy2000/math/blob/92d366b0ea7e524a0bfcf00e56fa9e6adc69194b/research/gilbreath-finite-feedback-norm-count-and-fibers.md) and [fiber moments and extremes](https://github.com/eliottcassidy2000/math/blob/07b3abf608b9caadf87e1e1e9003709d14baf9dc/research/gilbreath-feedback-norm-fiber-moments-and-extremes.md) separate attainable targets, uniform shortest laws, and the largest fiber. The following specifies which factors generate the Gaussian variation and which produce a finite non-Gaussian correction. The work concerns binary feedback laws, not carry words supplied by consecutive primes.

For each attainable degree-$n$ target $P$, let $F(P)$ be its number of shortest feedback laws. Give the target mass proportional to $F(P)^s$, for fixed real $s$. Thus $s=0$ samples targets uniformly; $s=1$ samples them by a uniformly chosen shortest law. Let $K$ count distinct split factors present, and let $D=\log_2 F-K$. Put $\alpha=2^{s-1}$.

1. The complete finite profile of split factors having multiplicity at least two converges **in total variation**. Independently for each split factor $f$ of degree $d$, draw $M_f$ with probabilities proportional to $(m+1)^s 2^{-dm}$ for $m\ge0$; keep $M_f$ only when $M_f\ge2$. Almost surely only finitely many are kept. In particular $D$ converges to the sum of $\log_2(M_f+1)-1$ over those kept factors.
2. $(K-\alpha\log n)/\sqrt{\alpha\log n}$ converges to a standard Gaussian, jointly independent of that limiting repeated-factor profile. The same normalized limit holds for $\log_2 F=K+D$.
3. $Y_n=\log_2 F/\log n$ obeys a large-deviation law at speed $\log n$ with rate $I_s(x)=x\log(x/\alpha)-x+\alpha$ for $x\ge0$ (continuous at zero) and infinity for $x<0$. In particular, fixed upper tails above $\alpha$ or lower tails below $\alpha$ have polynomial, not exponential-in-$n$, decay.

## Joint factor marking

At a split factor put $y=X^d$. To mark $K$ by $w$ and $D$ by $e^v$, its local series is
$$1+w\sum_{m\ge1}(m+1)^s e^{v(\log_2(m+1)-1)}y^m.$$
The order-one term is precisely $w2^s y$, independent of $v$. At inert factors the local series remains $(1-y^2)^{-1}$. Using the split-only pole from the previous moment calculation yields $(1-2X)^{-\alpha w}$ times an analytic factor on a disk strictly larger than radius $1/2$, uniformly for $w,v$ near $1,0$. Indeed the corrected local factors are $1+O(|X|^{2d})$ and the number of degree-$d$ factors is at most $2^d$. The value of the analytic factor at $X=1/2$ is nonzero near $w=1,v=0$. The usual binomial convolution (or [singularity transfer](https://epubs.siam.org/doi/10.1137/0403019)) gives the factor $n^{\alpha w-1}/\Gamma(\alpha w)$ with relative error $O_s(1/n)$ in that neighborhood.

For joint convergence with finitely many named multiplicities, replace the corresponding local series by its restricted version. The ratio at $X=1/2,w=1$ is exactly the claimed product of local probabilities. This replacement can be performed before removing denominator factors, so zeros of a local series elsewhere in the disk are irrelevant. With $w=\exp(t/\sqrt{\alpha\log n})$, its limit separates the centered Gaussian term $\exp(t^2/2)$ from every finite specification of multiplicities. For the tail of the profile, restrict **all** split factors of degree greater than $B$ to multiplicities zero or one. This leaves the same singular exponent and gives limiting no-repeat probability beyond $B$ equal to the product of their $(1+2^s 2^{-d})/\sum_{m\ge0}(m+1)^s2^{-dm}$. The product tends to one as $B\to\infty$ since the complementary terms are $O_s(4^{-d})$. Finite marginal convergence plus this tail estimate proves total variation on the countable space of finite profiles and joint independence of the Gaussian. At $s=0$, the limiting probability of *no* repeated split factor anywhere simplifies to $\prod_{f\text{ split}}(1-4^{-\deg f})$; in this event $F$ is exactly $2^K$. A nonempty profile need not rule out $F$ itself being a power of two.

## Rare logarithmic sizes

For any fixed real $\theta$, the moment of $\exp(\theta\log_2 F)$ is the ratio of the weight series with parameters $s+\theta/\log 2$ and $s$. Consequently its log divided by $\log n$ tends to $\alpha(e^\theta-1)$. This statement holds for every finite real $\theta$: the analytic correction at each such real parameter is positive, and still converges on a disk larger than radius $1/2$. Exponential Markov bounds and exponential tightness give the rate upper bound. For the lower bound at $x>0$ tilt by $\theta=\log(x/\alpha)$. Under the tilted measure, $Y_n$ converges in probability to $x$ by the same moment expansion; on a small neighborhood of $x$ the change-of-measure factor gives the rate lower bound. Let $x\downarrow0$ for neighborhoods of zero. In particular
$$\Pr_s(Y_n\ge x)=n^{-I_s(x)+o(1)}\quad(x>\alpha),\qquad
\Pr_s(Y_n\le x)=n^{-I_s(x)+o(1)}\quad(0<x<\alpha).$$
The statements at positive intervals do not assert pointwise probabilities at zero, where degree parity can matter.

This decomposition compares to [Golay centroid fibers](https://github.com/eliottcassidy2000/abstract-structures/blob/24e01803ecfdf4529ea3d5e6df80b0a2a83b609c/concepts/golay-affine-centroids/archive-notes.md) for the distinction between a target and its fiber, [Grassmann norm orbits](https://github.com/eliottcassidy2000/abstract-structures/blob/24e01803ecfdf4529ea3d5e6df80b0a2a83b609c/abstract-concepts/grassmann-joint-norm-rank-free-return-orbits.md) for the effect of sampling a representative instead, and [Delannoy diagonal counts](https://github.com/eliottcassidy2000/math/blob/b7167e2996d1bac2764555795a6bbd1db3571a83/05-knowledge/results/gk_extend_s112.out) for retaining the multiplicity distribution rather than an optimum.

## Finite replay

Group Euler factors by degree with the two coefficient identities for $Z$ and $L$. Compare five moments (powers zero through four) against direct enumeration of shortest law fibers in every degree through 13. The third-moment sequence begins 1, 0, 1, 8, 10, 32, 70, 176, 412, 944, 2188, 4976, 11428, 25664. This checks the underlying finite factor model, not the asymptotic claims numerically.

```js
function run(N=13) {
 const S=[],I=[],T=[];
 for(let n=1;n<=N;n++){
  let total=2**n-1, diff=-1;
  for(let d=1;d<n;d++)if(n%d===0){total-=d*T[d];diff-=d*(S[d]+((n/d)%2?-I[d]:I[d]));}
  T[n]=total/n; S[n]=(T[n]+diff/n)/2; I[n]=T[n]-S[n];
  if(!Number.isInteger(S[n])||!Number.isInteger(I[n])||Math.min(S[n],I[n])<0)throw Error("factor count");
 }
 const euler=[];
 for(let k=0;k<=4;k++){
  let G=[1n,...Array(N).fill(0n)];
  for(let d=1;d<=N;d++)for(const split of [true,false]){
   let F=[1n,...Array(N).fill(0n)];
   for(let j=1;j*d<=N;j++)F[j*d]=split?BigInt(j+1)**BigInt(k):BigInt(j%2===0);
   for(let l=0;l<(split?S[d]:I[d]);l++){
    const A=Array(N+1).fill(0n);
    for(let i=0;i<=N;i++)if(G[i])for(let j=0;j<=N-i;j++)A[i+j]+=G[i]*F[j];
    G=A;
   }
  }
  euler.push(G);
 }
 const third=[];
 for(let n=0;n<=N;n++){
  const map=new Map();
  for(let h=1<<n;h<1<<(n+1);h++){
   if(!(h&1))continue;let parity=0;for(let x=h;x;x&=x-1)parity^=1;
   if(!parity)continue;
   let rev=0;for(let j=0;j<=n;j++)if(h>>j&1)rev|=1<<(n-j);
   let prod=0;for(let j=0;j<=n;j++)if(h>>j&1)prod^=rev<<j;
   map.set(prod,(map.get(prod)||0)+1);
  }
  for(let k=0;k<=4;k++) {
   let result=0n;for(const x of map.values())result+=BigInt(x)**BigInt(k);
   if(result!==euler[k][n])throw Error([n,k,result,euler[k][n]].join());
  }
  third.push(String(euler[3][n]));
 }
 return third;
}
console.log(run());
```
