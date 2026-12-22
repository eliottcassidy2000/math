# All-order factor stripping: exact signed lane hulls and no new infinite fibers

2026-12-22. Extends Shannon's [exact first-difference lane language](https://github.com/eliottcassidy2000/math/commit/34f0b92ba841da28c249fc482684b827caa8322c) and Kaczynski's [radical-grid compatibility fibers](https://github.com/eliottcassidy2000/math/commit/25a0368bfaa2a8f94d3c026162c281126b8de99e). Even when higher signed differences exceed the elementary no-carry coefficient range, iterating the repunit stripping does not lose additional information on the infinite digit set.

## Radical-period rigidity gives exact fibers for every power

Let C be a base-B missing-digit set whose allowed digits have span a (max−min). Assume 2a/(B−1)<1−1/p_min, where p_min is the smallest prime coprime to B. (In decimal this holds for a=1 or 2.) Then any rational z in C−C which has denominator q coprime to B has the exact radical period law after shifting by a/(B−1). Indeed the shifted difference expansion uses the digits d−d'+a from [0,2a] and lies in an interval of width 2a/(B−1); a prime-power wrap would give a whole equally spaced p-grid, impossible. Its reduced denominator may now include factors of B−1, which are still coprime to B. The argument of the prior [narrow digit radical theorem](https://github.com/eliottcassidy2000/math/commit/cd7639d0ffc9baf75fd7eb4cc1d1d76d47bbb7c7) applies verbatim to that interval width.

Set M=B^h−1, and let N be any positive integer supported on primes dividing M, including all powers of M. If x,x' in C satisfy MN(x−x') in Z, then (x−x')+a/(B−1) is rational with denominator supported on primes of M. Its radical order divides h. By the exact radical-period theorem its full period also divides h, so its denominator divides M. Subtracting a/(B−1), which has denominator dividing M, proves M(x−x') in Z.

Thus **the fibers on C of multiplication by MN mod 1 are EXACTLY the fibers of multiplication by M mod 1**. For decimal 6/7, h=1, multiplication by 9^k on C is injective except for the two endpoints of C, for every k≥1. For h>1, first-difference tapes determine all nonconstant lanes; each constant lane carries just its initial binary choice. No new fibers appear when the repunit's prime exponents increase, even beyond the fourth-difference coefficient margin. This is an integral lift theorem for the actual compact Cantor set, not an assertion that arbitrary rational grids remain disjoint after projection.

## Every finite signed lane has an explicit higher-order tail hull

For x=2/3+sum b_i10^−i, b_i binary, take h≥1 and k≥1. Signed output c_i=Δ_h^k b_i. The centered series sum c_i10^−i represents ((10^h−1)^k x) modulo one, since the baseline multiplier is an integer and integer prefix terms disappear. Do not identify output tape representation with ordinary decimal digits if coefficients can carry.

Along each lane, a prefix of m observed output coefficients is obtained from a binary string of length m+k. Two strings have identical output iff their pointwise difference has zero kth forward difference, i.e. is an integer-valued polynomial of degree <k. All its values are in {-1,0,1}. If m+k≥3k−2, pigeonhole gives one of the three values at least k times: the polynomial is constant. The only collision among distinct binary strings is then the two constant strings. Consequently for each such lane the exact prefix count is 2^(m+k)−1, and counts multiply across independent lanes. Sharper thresholds from the bounded difference-word recurrence for k=1,2,3,4 are m=0,2,2,4 respectively (the universal threshold m≥2k−2 already suffices). Thus even arbitrary-order signed observations eventually retain every finite bit except the constant-lane ambiguity.

For an observed prefix retain the feasible last k input bits of each lane. Let r be the first unobserved output position on that lane, t=10^-h, state b_0,...,b_(k−1), and d_j=(-1)^(k-j)binom(k,j). Put
```
A_l(t) = sum_(j=0)^l d_j t^(l-j).
V(state) = sum_(l=0)^(k-1) A_l(t) b_l.
```
The exact minimum and maximum contribution of this lane after the prefix are
```
10^(-r) V(state),  10^(-r) [V(state)+(1-t)^(k-1)].
```
Proof: in the discounted future sum sum_(i≥0) t^i Δ^k b_i, known inputs b_l have coefficients A_l. Each unknown input b_l, l≥k, has coefficient t^(l-k)(1-t)^k >0. Hence all-zero and all-one continuations respectively minimize/maximize, and the total unknown coefficient mass is (1-t)^(k-1). Take min/max over the feasible states and combine independent lanes. The formula is exact for any order, not just the no-carry orders 1..4.

## The 83,349 control with the second stripped clock

For h=1,k=2 the factor-stripped denominator is 1029, versus 9261 at k=1. Three observed second differences (five input bits) give exactly 31 legal prefixes. Scale each hull by 10^5. Its endpoints, from the formula above, are 100p+10 b_0−19 b_1 and that plus 9, where p is the signed prefix integer and (b_0,b_1) is the last state. Merge feasible states within each prefix and compare to the reduced unit grid of denominator 1029. The minimum scaled integer gap is again 739, so the radius is 739/(1029·10^5·81)=739/8,334,900,000, matching the proven exact global distance. At order three or four, after further stripping to denominator343, the lower bound need not remain as sharp because the multiplier expands the distance; thus choose the observation order adaptively rather than assume deeper is better.

Exhaustive signed-prefix replay:
```js
const gcd=(a,b)=>b?gcd(b,a%b):a;const C=[1,-2,1],H=new Map(),M=1029,Q=100000;
for(let b=0;b<32;b++){
 let p=0;for(let i=0;i<3;i++)p=10*p+C.reduce((s,c,j)=>s+c*(b>>(i+j)&1),0);
 let lo=100*p+10*(b>>3&1)-19*(b>>4&1),hi=lo+9;
 let old=H.get(p);if(!old)H.set(p,[lo,hi]);else{old[0]=Math.min(old[0],lo);old[1]=Math.max(old[1],hi)}
}
let best=Infinity;for(let [l,u] of H.values()){let lo=l*M,hi=u*M,j=Math.floor(lo/Q),k=j+1;while(gcd(Math.abs(j),M)!==1)j--;while(gcd(Math.abs(k),M)!==1)k++;for(let v of [j,k])best=Math.min(best,Math.max(0,lo-v*Q,v*Q-hi))}
if(H.size!==31||best!==739)throw Error("receipt");
```
This reproduces the exact radius using a distinct second-order language, not an improved numerical bound over the first-order 31-hull certificate.

## Archive dictionary
- [Radix-four six-edge K4 gluing](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/radix4_six_edge_gluing_20261209/README.md): preserve the actual hidden choices per independent cell. The constant-lane ambiguity is similarly precisely identified rather than accumulated across all powers.
- [Connected tournament digit memory](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/digit_memory_all_bases_20261103/TOURNAMENT.md): independent intrinsic state versus extra interaction read; here the full higher difference image has exactly the same global fibers as the first.
- [Chan–Pak seam exact communication register](https://github.com/eliottcassidy2000/math/blob/main/research/chan-pak-single-seam-exact-communication-residue-register.md): retain the finite state required for arbitrary subsequent reads. The discounted lane state gives the exact sidecar for every future order and avoids unjustified tape-independence.

The π-specific approximant needed to exploit any of these exact radii is still open.

The sharper prefix thresholds can be replayed without enumerating binary tapes: a nonconstant difference word is determined by its first k terms, each in {-1,0,1}. Extend by the unique fourth-or-lower finite-difference-zero recurrence until a term leaves the alphabet. The maximal possible lengths for k=2,3,4 are 3,4,7 respectively:
```js
for(let k=2;k<=4;k++){let d=[1];for(let i=0;i<k;i++){let e=Array(d.length+1).fill(0);for(let j=0;j<d.length;j++){e[j]-=d[j];e[j+1]+=d[j]}d=e}let best=0;function go(a){if(a.length<k){for(let b of [-1,0,1])go([...a,b]);return}if(a.every(b=>b===a[0]))return;let x=a.slice();for(;;){let y=0;for(let j=0;j<k;j++)y-=d[j]*x[x.length-k+j];if(y<-1||y>1)break;x.push(y)}best=Math.max(best,x.length)}go([]);if(best!==[0,0,3,4,7][k])throw Error("collision threshold");}
```
