# Small-wall Collatz entrances have a stationary Poisson clock

Build on [Riemann's exact stationary entrance rate](https://github.com/eliottcassidy2000/math/blob/202b84831c9869c1df6bd16b820f001f76c1aa76/research/riemann-collatz-small-wall-stationary-entrance-law.md) for the fair affine chain (X↦X/2) or (X↦(3X+1)/2). Let μ be its stationary law, and let p_b be the stationary rate of entrances from X>b to X≤b. As b↓0, the number of entrances in the first floor(t/p_b) steps tends to Poisson(t). In particular p_b times the first future entrance tends to a mean-one exponential from stationarity. This is a finite-horizon limit on the rescaled clock, not an identification of the infinite-time decay rate R(b).

## Extract the long string of even bits first

Choose m with a=2^m b in [1/4,1/2). To enter by time i from above b, all last m bits must be even: an odd update creates height at least 1/2, and fewer than m further even steps leave a height greater than b. Given those m even bits, the entrance is exactly the event
```text
X_(i−m) ∈ (a/2,a].
```
The factorization gives p_b=2^(−m) μ((a/2,a])=μ([0,b])/2, as in Riemann. This is comparable to 2^(−m), uniformly in a: for any x<1/2 only the even branch can give X′≤x, so μ([0,a/2])=μ([0,a])/2, and μ([0,1/4])>0 by any sufficiently long even run starting from a bounded interval of positive stationary mass.

## Finite-memory replacement with a vanishing relative error

Replace X_(i−m) by Y, obtained by running only the preceding m bits from height zero. This approximation is downward. The stationary chain exists by the negative mean logarithm of the multiplier; its perpetuity has finite q-moment for q=1/2 by subadditivity and the geometric factor ρ(q)<1. Thus E|X_(i−m)−Y|^q≤ρ(q)^m E_μ X^q.

The stationary law is atomless. If it had an atom of maximal positive mass, stationarity would force both affine preimages to have that mass. Iterating the even preimage would give distinct atoms at doubled positive heights, which is impossible. (Zero has no mass because some odd bit occurs in the past almost surely.) Atomlessness gives uniformly vanishing mass in shrinking neighborhoods of a/2 and a. Thus the probability that the replacement changes interval membership is o(1), uniformly in a. It concerns bits before the required suffix, so the total probability of an entrance-indicator mismatch is 2^(−m)o(1). On floor(t/p_b) steps the probability of any mismatch is o(1).

## Short dependence without clustering

Each replacement indicator reads just a 2m-bit window. Indicators at two times less than m apart cannot both fire: if the earlier indicator fires, the intervening d bits in the later source estimate are all even, and recomputing from zero with a truncated source history can only decrease the earlier estimate. The later source estimate is at most 2^(−d)a≤a/2. The same conclusion holds at d=m (the later source estimate is zero). Thus any feasible k simultaneous hits have disjoint compulsory even suffixes and probability at most 2^(−mk).

For fixed k, among ordered distinct k-tuples of times in the observation horizon n, there are O_k(m n^(k−1)) with two windows overlapping. Their entire factorial-moment contribution is O_k(m n^(k−1)2^(−mk))=o(1). All remaining tuples have independent windows and single-hit probability p_b(1+o(1)); their contribution tends to t^k. This proves the Poisson law by factorial moments, and the first-entrance tail follows by the zero-count event.

The same argument applies to disjoint subsets of the entrance interval whose boundaries have zero μ-mass: along any subsequence a→a₀, the marked clock has independent Poisson colors with probabilities given by μ conditioned on (a₀/2,a₀]. For example the normalized entrance height X_i/b has the limiting mark law of Y/a₀ for Y sampled from that conditional stationary distribution. The normalization is by *entrances*, not the more frequent visits that stay under the wall across consecutive even steps. The result parallels the [marked Pell Poisson clock](https://github.com/eliottcassidy2000/math/blob/01c23356a0bb11d9b74062e8b5e5f2bebcd400a9/research/littlewood-erdos367-pell-poisson-clock-arbitrary-menus.md), but here the memory cut uses affine contraction instead of a fixed geometric target.

## The escape coefficient varies by at least 1.2 percent across dyadic phases

[Riemann's leading law](https://github.com/eliottcassidy2000/math/blob/757feb8438dd9ef26e1db68c1d65291aedb38f8b/research/riemann-collatz-small-intercept-leading-escape-law.md) gives the phase coefficient F(u)/(2u) for b=2^(−m)u, and his [negative-slope test](https://github.com/eliottcassidy2000/math/blob/4ec407880b08e23d338bed1dac67ec9633d62724/research/riemann-collatz-small-intercept-leading-escape-law.md#the-leading-coefficient-is-genuinely-nonconstant) proves it is nonconstant. A quantitative bound follows from the nonnegative stationary mass F(50)−F(32).

Write C=min_{1/2≤u≤1} F(u)/u and D=max_{1/2≤u≤1} F(u)/u−C. Here C>0. Use the stationary identity F(x)=2F(x/2)−F((x−1)/3), taking F(x)=0 for x≤0; in the base range use F(2u)=2F(u) for 0<u≤1/2 (the law is atomless at the endpoint). Expanding F(50)−F(32) expresses it as Σ a_u F(u) on [1/2,1]. Exact rational sums give
```text
Σ a_u u = −107/81,   Σ_(a_u>0) a_u u = 8914/81.
```
Consequently (0≤F(50)−F(32)≤−107C/81+8914D/81), so D/C≥107/8914>0.012. Equivalently the maximum leading escape coefficient is at least **9021/8914 times** its minimum. This needs no numerical approximation of the stationary law.

### Exact coefficient replay

The integer m below represents x=m/d. Normalize base phases to [1/2,1], and weights are stored in sixteenths (all the dyadic scales used by these two expansions divide 16).
```js
function gcd(a,b){return b?gcd(b,a%b):a;}
function put(M,key,w){M.set(key,(M.get(key)??0)+w);}
function expand(n,d,w,M){
 if(n<=0)return;
 if(n<=d){
   while(2*n<d){n*=2;w/=2;}
   if(!Number.isInteger(w))throw Error("coefficient scale");
   const g=gcd(n,d);put(M,[n/g,d/g].join("/"),w);return;
 }
 expand(n,2*d,2*w,M);expand(n-d,3*d,-w,M);
}
const M=new Map();expand(50,1,16,M);expand(32,1,-16,M);
function G(a,b){return b?G(b,a%b):a;}
let L=1n;for(const r of M.keys()){let d=BigInt(r.split("/")[1]);L=L/G(L,d)*d;}
let t=0n,p=0n;
for(const [r,w] of M){const [n,d]=r.split("/").map(BigInt);const v=BigInt(w)*n*(L/d);t+=v;if(v>0n)p+=v;}
if(81n*t!==-107n*16n*L||81n*p!==8914n*16n*L)throw Error("coefficient sums");
```
