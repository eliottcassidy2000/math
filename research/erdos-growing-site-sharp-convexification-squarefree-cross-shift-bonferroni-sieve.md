# Uniform growing-site realization of the sharp two-ramp loss

Extends [Shannon's all-order sharp local coefficient](https://github.com/eliottcassidy2000/math/commit/bbd1546c3857ce3196cc9e1b0e1c2e8e19303708), [his fixed-profile global sieve](https://github.com/eliottcassidy2000/math/commit/c32efc117760c1216924bcd9fe586b7928a6e5a5), and [our mixed four-site sharp examples](https://github.com/eliottcassidy2000/math/commit/018b804eff493eff880764f9d462ffc6e93f5261). The new point is a dimension-uniform physical construction: not just each fixed n, but n=o(sqrt(log X) log log X). The analytic error in a growing-n CRT mean transfer is NOT assumed uniform here; this theorem concerns the leading period score itself.

Fix n>=3, partition the site labels into groups of sizes a,b with a+b=n. Let p be a prime in (2n,4n), supplied by Bertrand, and integers k>h>=1. Put P=p^h,T=p^k and shifts
```
0,P,...,(a-1)P;  v,v+T,...,v+(b-1)T,  T<=v<=2T.
```
We will choose v=1 mod p. All cross differences v+jT-iP are positive and at most (n+2)T. Intra-group differences have a p-power factor times an integer <n. The diameter X is between T and (n+2)T, hence log X=log T+O(log n).

**Theorem.** Uniformly for n=o(sqrt(log T) log log T), there are at least T exp(-O(n)) separating shifts v in [T,2T] for which:
- at p the two groups are disjoint already modulo p, with respective cluster lengths exactly h and k;
- at odd or even q<=2n other than p, the maximum difference valuation satisfies K_q log q=O(log n);
- at every remaining prime q distinct from p, no squared prime divides any pair difference.
In particular the aggregate positive local reward from primes other than p is O(n²), uniformly across all powerful order profiles (since alpha_i<=1).

## 1. Pin a small-prime frame

Put m=ab<=n²/4. For q<=2n, let e_q be least integer >=2 with q^e_q>2m. At most m residues of v modulo q^e_q make any cross difference zero. Choose one safe residue for each such prime and v=1 mod p, independently; their CRT period C has
```
log C <= log p + sum_{q<=2n} (log(2m)+2 log q) = O(n)
```
by the elementary Chebyshev prime-counting upper bound. At each small q all differences are now bounded in valuation (intra-group v_q<=log_q n), hence sum_{q<=2n} K_q log q=O(n).

For q>2n,q!=p, all within-group differences are units. The cross-difference test forbids at most m residues modulo q². Denote its actual fraction beta_q. Uniformly
```
0<=beta_q<=m/q²<=1/16;
sum_{q>2n} beta_q <= U := max(1,C0*n/log(2n))
```
for a sufficiently large absolute C0, by dyadic summation of Chebyshev's bound. The corresponding infinite density product is >=exp(-2U). All of these assertions are uniform in h,k and the group sizes; no randomness of the residue pattern is invoked.

## 2. Truncated Bonferroni, not the full CRT period

Choose z=ceil(100 n² exp(3U)), and an odd integer s>=10U with s<=10U+2. Count v in the fixed small-prime AP satisfying every forbidden-square test at q<=z, q>2n,q!=p. For any subset of j such primes, exact CRT gives its joint forbidden fraction as the product of beta_q, *with count error at most m^j*, since each forbidden residue choice gives one class modulo its joint period times C. The lower Bonferroni sum through odd order s gives the product density to within
```
sum_{j>s} U^j/j! < exp(-2U)/8.
```
Indeed elementary symmetric sums are <=U^j/j!, and j!>=(j/e)^j. The total count error over all inspected subsets is at most
```
sum_{j<=s} (m z)^j <= (1+m z)^(s+1)
 = exp(O(U²+U log n)).
```
This is where one saves exponentially over multiplying every modulus up to z. Our regime guarantees U²+U log n+n=o(log T), so the count error is o((T/C)exp(-2U)). Thus the lower sieve count is at least (3/4)(T/C)exp(-2U) for all sufficiently large T in the regime.

For the omitted q>z any nonzero cross difference has q<=sqrt((n+2)T). Within the AP, each prohibited residue modulo q² discards at most T/(Cq²)+1 points. Thus outside the truncated bank the loss is
```
<= m*T/C * sum_{q>z} q^-2 + m*sqrt((n+2)T)
<= O(m*T/(Cz) + m sqrt(nT)).
```
Both terms are <(1/4)(T/C)exp(-2U) eventually by the chosen z and log C=O(n). Therefore at least (1/2)(T/C)exp(-2U)=T exp(-O(n)) shifts survive. This is a positive-density-in-log-scale construction on actual integers, not a Haar independent-label assumption.

## 3. Uniform leading period-gap sharpness

For a prescribed bounded or varying order profile, use any maximizing partition from Shannon and Parmenides's local two-ramp formula, with rates A>B>0 and delta=A-B. (Unused labels may be moved to the larger group because c(A,B)=B delta/(sqrt(A)+sqrt(delta))² increases with A.) Choose h as the nearest feasible integer to k(1-sqrt(delta/A)); the two-ramp maximum height loss is c(A,B)k+O(n), with c(A,B)=(delta/B)(sqrt(A)-sqrt(delta))². For profiles whose maximizing rates degenerate or whose first branch is shorter than one layer, rounding and the nonnegative bound suffice at the same O(n) additive precision; a nonexistent positive partition gives coefficient zero. The budget is the nearest integer depth to Ah/B, multiplied by log p. For actual activation the per-prime discrepancy from the unactivated path is at most sum_i alpha_i(r_i-1) log p=O(n R log n), R=max r_i.

All other primes can change the actual integral and fractional scores by at most O(n²) in total. Therefore, for C_n the exact maximizing local coefficient, these literal integer offsets realize a global positive period-budget overestimate at least
```
C_n log X - O(n² + n R log n)
```
in the uniform regime above. Here p depends on n but not k for fixed n. This yields deep-tree sharpness at growing width with bounded R, rather than only a fixed-profile existence theorem. No claim is made for the separate growing-prime indivisible activation jump or for full finite shifted powerful-part moments.

## Three historical mechanisms

- [December dimension-uniform Gilbreath geometric bank sieve](https://github.com/eliottcassidy2000/math/commit/979a8fa7b81e039619f8fb537e9bd4c41810467a) explicitly grows cone size rather than hiding it in a fixed constant. Our square-factor sieve uses lower truncated inclusion-exclusion, in contrast with its upper count of structured prime cones.
- [June LRC division-point sieve incompleteness](https://github.com/eliottcassidy2000/math/commit/60498f8e01937042f084066dcf8db0985716167c) distinguishes completeness of a fixed finite witness bank from actual unrestricted behavior. The explicit large-square tail is essential here; finite CRT alone would not certify the construction.
- [Abstract-structures fixed-gap admissibility large-sieve ceiling](https://github.com/eliottcassidy2000/abstract-structures/commit/690007a6045b0f5cbb2f7a12898ffd99da0f526e) keeps missing classes in one common physical frame. Its large-sieve upper bound is different from our Bonferroni lower bound, but the common-frame requirement is literal.

## Small physical replay
Actual squarefree-cross tests with bounded high-power vetoes on six widths from 5 through 50 (T=p³,h=2). This is a literal finite sanity check of the shifts, not a proof of the asymptotic parameter regime. The theorem above uses Bonferroni rather than finite scanning.
```js
function isP(x){for(let d=2;d*d<=x;d++)if(x%d===0)return false;return x>=2}
function fixture(n){let a=Math.floor(0.65*n),b=n-a,p=2*n+1;while(!isP(p))p++;let P=p*p,T=P*p,m=a*b,good=new Uint8Array(T+1).fill(1);let shifts=[];for(let i=0;i<a;i++)for(let j=0;j<b;j++)shifts.push(j*T-i*P);for(let q=2;q*q<=(b+1)*T;q++)if(isP(q)){if(q===p){for(let x=(p-T%p)%p;x<=T;x+=p)good[x]=0;continue}let Q=q*q;if(q<=2*n)while(Q<=2*m)Q*=q;let R=new Set(shifts.map(s=>((-(T+s))%Q+Q)%Q));for(let r of R)for(let x=r;x<=T;x+=Q)good[x]=0}
let count=0,v=0;for(let i=0;i<=T;i++)if(good[i]){count++;if(!v)v=T+i}if(!count)throw Error(n);let maxSmall=0;for(let d of shifts.map(s=>v+s)){let x=d;for(let q=2;q*q<=x;q++)if(isP(q)&&x%q===0){let e=0;while(x%q===0){x/=q;e++}if(q>2*n&&q!==p&&e>1)throw Error([n,d,q,e]);if(q<=2*n)maxSmall=Math.max(maxSmall,e*Math.log(q))}}return {n,p,T,count,v,maxSmall}}
text([5,10,20,30,40,50].map(fixture));
```
