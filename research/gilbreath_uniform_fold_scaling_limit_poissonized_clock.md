# A universal limiting law for the uniform-driver reset time

This extends the [exact bounded size chain](https://github.com/eliottcassidy2000/math/commit/bfefba8305a89f49d1e45c6e2393c0f6ad7038d1), [Riemann's mean constant](https://github.com/eliottcassidy2000/math/commit/8e7853bf8cfd312dc0c322afa84d50b2df4be473), and [Hardy's fixed-cap tail](https://github.com/eliottcassidy2000/math/commit/9e1b04555182ff5bc1fab85b67a594b010811cd3). Drivers are fresh uniform draws from 0,…,C and the step-two entrance lies inside [0,C]. Let T_(C,k) be the discrete reset time starting with k adjacent pairs. When C→∞ and k→∞ with 2k≤C, T_(C,k)/(C+1) converges to one universal continuous distribution W. In fact a coupling satisfies
```
E |T_(C,k)/(C+1) − W| ≤ sqrt(3/(C+1)) + 2/(k+1).
```
Its mean is the known limiting mean coefficient. This describes the independent driver model, not a claim about actual prime gaps.

**Poissonization.** Run the discrete chain at the arrivals of an independent Poisson clock of rate C+1, i.e. use independent exponential waiting times of mean 1/(C+1) between attempts. The resulting time V_k has holding rate 2k−1 at state k and the same conditional destination law as in the discrete chain. It is therefore independent of C in distribution. Coupling both clocks using the same attempts gives V_k=sum_{j≤T_(C,k)} E_j/(C+1) with E_j independent mean-one exponentials independent of the attempts. The conditional variance of the difference is T_(C,k)/(C+1)^2; the bound E T_(C,k)≤3(C+1) gives the first term above by Cauchy–Schwarz.

**Monotone limit.** For a discrete step from state k, the probability of landing at or below j<k is max(0,4j−2k+3)/(C+1); count the permitted relative driver locations with min(u,2k−u)≥2(k−j)−1. This probability decreases with k for each fixed j, and is one when j≥k. Common uniform quantiles therefore keep the chains ordered, and one can use the same Poisson attempt clock when comparing any two finite initial k, taking C sufficiently large for both. Their absorption times V_k are stochastically increasing. Couple the distributions by their quantiles and take the increasing limit W, finite almost surely by the uniform mean upper bound. Riemann's bound on the mean differences gives E(W−V_k)≤2/(k+1) in that coupling. Glue it to the preceding Poisson attempt coupling to obtain the stated error. Every V_k for k≥1 is an independent mean-one exponential final wait plus its time to reach state one. Those earlier times are tight by the uniform expectation bound, so any subsequential limit yields W as a convolution with a mean-one exponential. In particular W is continuous and nondegenerate.

**An exact transform.** Let L_k(s)=E exp(−s V_k), s≥0, and L_0(s)=1. With m=floor(k/2), c_k=3 for even k and 1 for odd k, the holding times give
```
L_k(s) = [4 sum_(j=m+1)^(k−1) L_j(s) + c_k L_m(s)]/(2k−1+s).
```
Its decreasing limit is the Laplace transform of W and the truncation error is at most 2s/(k+1). For example at s=1 the limit lies between 0.2335659 and 0.2335860. The following computes L_N(1) from below; the accumulated round-down error is at most N/D by induction on the nonnegative weights (their sum is at most one).
```js
const N=100000,D=10n**25n, A=[D],P=[D];
for(let k=1;k<=N;k++){
 const m=k>>1;
 const v=(4n*(P[k-1]-P[m])+BigInt(k%2?1:3)*A[m])/BigInt(2*k);
 A.push(v); P.push(P[k-1]+v);
}
if(A[N]!==2335859791989027539095248n)throw Error("certificate");
```
