# Erdős #25: all-order rare-mark cumulants and compensated Poisson limit

This is a fixed-law extension of [Hardy's named thinning and covariance](https://github.com/eliottcassidy2000/math/blob/19e51267cc198651300af65aeeb4a8b9cf035b2f/research/hardy-erdos25-named-thinning-transform-and-exact-cross-retention-covariance.md), conditional on the quenched survivor model. It does not establish arithmetic half-pressure or an actual escaped joint limit.

Let nu be a fixed finite measure on the finite-original-hit carrier; H(x) a finite set of named original marks, d(x)>=0 the integer extra multiplicity. Assume M=int d<infty. For independent uniform U_q shared across all retentions, write
```
G_p = int [1-(1-p)^d]/p * 1[all U_q>p for q in H] dnu
Y_p=G_p-E G_p,    a_q=int_{q in H} d dnu.
```
Assume sum a_q²<infty, exactly the finite covariance scale in Hardy's theorem; sum a_q may diverge. Then for every k>=2,
```
lim_(p->0) E[Y_p^k]/p = lim_(p->0) cumulant_k(Y_p)/p
 = (-1)^k sum_q a_q^k.
```
More strongly, for fixed t_1,...,t_j>=0 and real theta_1,...,theta_j,
```
lim_(eps->0) ( E exp(i sum_i theta_i Y_(eps t_i)) - 1 )/eps
 = sum_q int_0^max(t_i) [
     exp(-i a_q sum_{i:u<=t_i}theta_i)-1
      + i a_q sum_{i:u<=t_i}theta_i ] du.
```
Interpret Y_0=0. The signed linear compensation is essential if sum a_q=infty.

Consequently summing floor(1/eps) independently marked realizations of the centered process Y_(eps t) gives convergence in finite-dimensional distribution to the compensated pure-jump process
```
-Z(t) = -sum_q a_q (N_q(t)-t)
```
with independent unit-rate Poisson clocks N_q. The series converges in L² at each time. Its covariance is min(t,s) sum a_q², matching Hardy's min kernel but not Gaussian unless all a_q vanish. When there are infinitely many nonzero masses it has infinite jump activity; sum a_q controls absolute variation of the jumps, not existence of the compensated series. This statement uses independent repetitions of the mark field, not a claim that a single original realization has Gaussian or Poisson fluctuations after time rescaling.

## Proof via conditional projection, not an unjustified tail expansion

First condition on a prefix J of finitely many named uniforms, retaining their shared across-retention coupling, and set Z_p^J=E[Y_p | U_q,q in J]. Every G_p lies in [0,M]. In this finite prefix, all marks exceed eps tmax except on a probability O_J(eps) event. Two different prefix marks both fall in that interval with probability O_J(eps²). Conditional expectations of the unselected tail survivors converge to one pointwise because H(x) is finite, and response factors converge to d bounded by d. Thus when one prefix mark q is in the small interval eps du, its effect on coordinate i tends to -a_q*1[u<=t_i], by dominated convergence. The no-hit conditional vector tends to zero after centering, and its first order is exactly the opposite of the total singleton first-order contribution, since each projected coordinate is centered. More formally, the no-hit probability is 1-O(eps), all other vectors are bounded, and E Z=0; hence the no-hit centered vector is O_J(eps) and its scaled value tends to the integral of the positive compensation. Multiply-hit effects are bounded and O_J(eps²). This proves the claimed finite-prefix characteristic expansion.

Now let X=sum theta_i Y_(eps t_i), X_J=E[X|prefix]. Conditional Efron–Stein over the independent tail uniforms gives
```
E (X-X_J)^2 <= eps tmax (sum |theta_i|)^2 sum_(q not in J) a_q².
```
Indeed resampling U_q can change the sum by at most (sum |theta_i|)a_q, and no change occurs unless at least one of the old/new marks is at most eps tmax (probability <=2 eps tmax). Apply this to finite tails and pass to the infinite sequence by L² conditional-expectation convergence of the bounded variables. For real z,w, the exponential has Taylor remainder |exp(i(z+w))-exp(iz)-i exp(iz)w|<=w²/2. The linear term vanishes upon conditioning. Thus
```
|E exp(iX)-E exp(iX_J)|/eps
 <= (tmax/2)(sum |theta_i|)^2 sum_(q not in J) a_q².
```
This tends to zero uniformly in eps as the prefix grows. The infinite characteristic sum converges absolutely by the same quadratic Taylor bound. Taking the finite-prefix limit and then the tail proves the formula, without any assumption on sum a_q or overlap among the original H sets.

Use the same projection with f(z)=z^k at one retention: on [-M,M] its second derivative is bounded, so the discarded conditional variation costs at most O_k(M^(k-2) p sum_tail a_q²). The finite-prefix moment coefficient is (-1)^k sum_J a_q^k, and the no-hit term is o(p) for k>=2. The cumulant equals the moment to first order because each non-singleton product involving two centered moments is O(p²); partitions with singleton moments vanish. This yields the all-k assertion. Independent repetition convergence follows by raising the single-copy characteristic function to floor(1/eps); the limit exponent is that of the indicated compensated independent Poisson series.

## Recoverable but anonymous jump spectrum

The complete small-retention cumulant sequence for k>=2 recovers the finite positive measure mu=sum_q a_q² delta_(a_q), since its ordinary moments are sum a_q^(k+2) and it is supported on [0,M]. Polynomial approximation on a compact interval makes the moment problem determinate. Each positive atom x in mu identifies multiplicity mu({x})/x², so these reads recover the multiset of positive a_q but not their names, nor the complete (H,V) law. This complements the named-centered retention transform, which can recover more information. In particular the covariance alone does not determine the jump process: masses (1/2,1/2) and (1/sqrt2) have equal second sum but different third sum (as abstract nonnegative mark masses).

A concrete rare fluctuation lesson for #25: a single-law small-p variance is blind to the actual mark spectrum unless one retains all orders, and a zero first-order covariance is equivalent to no positive marked mass on the finite-W carrier. It says nothing about excess that lives on W=0, which is deterministic under these marks. This is an identification theorem, not a proof of the remaining arithmetic zero-excess criterion.

## Exact finite replay

840 exact coefficient checks, k=2,...,8, 120 seven-point five-mark banks. The code enumerates all finite outcomes and obtains the first-order central-moment coefficient by truncated polynomial arithmetic, independently of the one-hit formula.

```js
let seed=3812;function rng(n){seed=(Math.imul(seed,1664525)+1013904223)>>>0;return (seed>>>8)%n}
let checks=0;const C=(n,k)=>{let z=1n;for(let i=1;i<=k;i++)z=z*BigInt(n-i+1)/BigInt(i);return z};
for(let t=0;t<120;t++){
 let data=Array.from({length:7},()=>({h:rng(32),d:1+rng(5),w:BigInt(1+rng(6))})),K=5,st=[];
 for(let S=0;S<(1<<K);S++){
  let pop=S.toString(2).replace(/0/g,"").length,g=[0n,0n];
  for(let {h,d,w} of data)if(!(h&S)){g[0]+=w*BigInt(d);g[1]-=w*C(d,2)}
  let prob=pop===0?[1n,-BigInt(K)]:pop===1?[0n,1n]:[0n,0n];st.push({g,prob})
 }
 let mean=st.reduce((v,{g,prob})=>[v[0]+g[0]*prob[0],v[1]+g[1]*prob[0]+g[0]*prob[1]],[0n,0n]);
 let a=Array.from({length:K},(_,q)=>data.reduce((s,x)=>s+((x.h&(1<<q))?x.w*BigInt(x.d):0n),0n));
 for(let k=2;k<=8;k++){
  let v=0n;for(let {g,prob} of st){let x=g[0]-mean[0],y=g[1]-mean[1];v+=x**BigInt(k)*prob[1]+BigInt(k)*x**BigInt(k-1)*y*prob[0]}
  if(v!==a.reduce((s,x)=>s+(-x)**BigInt(k),0n))throw Error("moment");checks++
 }
}
if(checks!==840)throw Error("checks");
```

## Three historical routes

- [June monad-explorer factorial compound-Poisson law](https://github.com/eliottcassidy2000/math/commit/41a3a2e76c310510d655190d496e219d214f9a75) represents factorial cumulants by an exponential Lévy measure and distinguishes the classical and free endpoints. Here the actual weighted original-hit marks produce an atomic, compensated classical Lévy measure; no factorial or free law is asserted.
- [THM-589 metagraph H-variance via NUD succession](https://github.com/eliottcassidy2000/math/blob/849ebd1dc35d97118796a04959fdac7afea4281c/01-canon/theorems/THM-589-metagraph-H-variance-closed-form-nud-succession.md) identifies a Poisson adjacency contribution hidden in the variance, and the leading 2/n correction via a single-three composition. Here the single physical mark similarly carries the whole first-order covariance, extended to all cumulants and the joint process.
- [July S233 connected-cumulant cascade](https://github.com/eliottcassidy2000/math/commit/4414104606cc37ff0be19c42096524e80043b2a5) seeks the connected contributions before summing different supports. Here centered-moment projection proves the first-order connected contribution is exactly a single named mark. The old LRC conjectural cascade is not assumed.

Open: uniformization over actual arithmetic joint limits, and whether arithmetic structure excludes the positive atomic marked masses or remaining unmarked deterministic excess.
