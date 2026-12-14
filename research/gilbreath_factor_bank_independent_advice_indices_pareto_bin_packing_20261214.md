# Separate advice indices turn the factor-bank law into bin packing

[Ramanujan's one-selected-bank theorem](https://github.com/eliottcassidy2000/math/blob/cee6a6eedafdf28dc16332655256e8c7a81ccabc/research/ramanujan_gilbreath_factor_bank_advice_pareto_tradeoff.md) permits factor-aware advice to choose one of H^alpha precompiled banks, each storing at most H^c factor primes. Here choose up to b banks from the same fixed library, independently specifying their indices, with b a fixed integer. Certify a mark if some chosen bank contains a factor of it. Banks are compiled before the launch; no assertion is made that the fold predicts their indices.

Under the same genuine H-rough corridor and subpower hypotheses and [fixed-mark Pareto law](https://github.com/eliottcassidy2000/abstract-structures/blob/ded2fcaad761e60de94119ad0a034341b1cbd28c/abstract-concepts/gilbreath-prime-launch-least-factor-pareto-marks.md), let V_i be independent Pareto(1) exponents and W_i=(V_i−c)_+. The **optimal limiting fraction** certifying at least j of k marks is
`Pr(the j smallest W_i fit into b bins of capacity alpha).`
This is individual bin capacity, not just total capacity. At b>=j the answer reduces to the Binomial(k,1−1/(c+alpha)) upper tail. At b=1 it reduces to the single-bank theorem. The same result holds for fixed separate libraries of parameters (c_l,alpha_l): instead assign each successful address to a query l and charge it (V_i−c_l)_+ in that library's alpha_l bin. For heterogeneous libraries one may still test the j smallest V_i, because every transformed cost is nondecreasing in V_i.

## Upper bound

For each finite subset I of marks, single-library success with sum_(i in I)(V_i−c)_+>alpha+epsilon has normalized count o(1), uniformly over the bank. This is the upper half of Ramanujan's product-congruence argument: truncate and discretize the log-factor marks, charge one bank by the product of reciprocal factor sums over I, and take the union over its at most H^alpha entries. Importantly, the exceptional set excludes **any** such bank for I, not just one prespecified selection. Union over the finitely many subsets I (and the fixed finite libraries in the heterogeneous case). At every other successful launch assign each queried mark to a bank that paid it. Every formed group lies below alpha+epsilon. A group with more expensive content than its individual capacity is negligible even if other advice indices have spare room. Let epsilon drop to zero. Interchange of this limit with the Pareto law is valid: for each fixed nonempty group the sum has no atom at a strictly positive capacity, and there are finitely many candidate partitions.

## Lower bound

Fix finitely many exponent grid profiles and their group assignments on which every positive-capacity load is **strictly** below its capacity. Apply the single-bank chunk construction separately to every profile's group. Each group costs O(H^sumload) banks of at most H^c primes. The union of all bank families, for all those groups and all profiles, still has size <=H^alpha for large H, because the profiles and number of groups are fixed and every load has strict slack. Distinct role grids do not require distinct copies of the same physical bank. Advice can then choose one appropriate bank per group on a given launch. Refine the grids from inside and truncate tails as in the single-bank result. For zero-capacity libraries use one cutoff bank with c_l in place of c, controlling the boundary using continuity of each V_i at c_l. With identical zero-capacity banks, b fixed banks have the same cutoff exponent as one. The same reasoning handles equality on the boundary after passing to the limit.

If only H^alpha **tuples** of b banks may be specified in advance, their available unions are merely H^alpha effective banks of capacity bH^c. The constant factor b does not change the exponent c in the one-bank upper bound. Conversely put a winning one-bank choice in the tuple and ignore the other entries. Thus one shared advice index and b independently selected indices are not interchangeable.

## Three marks and two opens

For k=j=3 and c=alpha=1, two independent bank indices give probability
`1/27 + log(2)/9 = 0.1140533904...`.
All three W_i must be <=1, an event of probability 1/8. They fit two bins if and only if their smallest pair sums to at most one. With smallest W_i=x, failure within the box has probability
`3 integral_0^1 [(1+max(x,1−x))^(−1)−1/2]^2 dx/(1+x)^2`.
The part x>=1/2 is 1/216. For x<1/2, use x/((1+x)(2−x))=(−1/(1+x)+2/(2−x))/3, giving 1/12−log(2)/9 there. Subtract their sum from 1/8. For comparison, three independent indices attain the entire 1/8. There is no assumption of independent primes here: the independence used is only the limiting fixed-mark law. The comparison is a fixed-menu statement about a factor-aware oracle, not a cost bound on an actual live fold.

## Many furnished marks at the critical free fraction

The bank boundary has no leading-order fragmentation cost in [Ramanujan's critical many-mark window](https://github.com/eliottcassidy2000/math/blob/26fa7bfb7f0a85043dc23ff675715151f571bbcd/research/ramanujan_gilbreath_factor_advice_critical_many_mark_window.md). For any deterministic list let S be the total of its j cheapest costs and M their maximum. If A_b is the smallest common capacity making the list fit into b bins, then
`S/b <= A_b <= S/b+M.`
For the upper bound, repeatedly put the next item in a currently least-loaded bank. Immediately before the last item of whichever bank finishes largest, its previous load was at most the then-average load, bounded by S/b. The lower bound is additive.

For fixed c>1 put p=1−1/c, sigma=sqrt(p(1−p)), and j=floor(kp+beta sqrt(k)). At the critical window the number of positive needed costs is sqrt(k)(beta−sigma Z)_+ in distribution, from the binomial count of zero costs. Positive costs on the right of zero have density 1/c² before conditioning on positivity. Consequently their first O(sqrt(k)) order statistics are of order k^(-1/2); the sum S converges to (c²/2)(beta−sigma Z)_+², as in the one-bank formula. In particular M=o_p(1). The deterministic inequality gives
`A_b => (c²/(2b))(beta−sigma Z)_+²`
for fixed b. Thus in this double limit separate bins and a pooled capacity b alpha have the same leading success probability even though their exact finite laws differ. For c=2, beta=0, alpha=1/2 the limit is Phi(sqrt(b)); for positive alpha and general beta it is Phi((sqrt(2b alpha)/c−beta)/sigma). With one shared index using exponent b alpha, the leading critical limit is the same; with one shared index at exponent alpha it remains the one-bank limit. These statements take the prime limit before the many-mark limit and make no claim about growing live-fold menus.

## Replay

```js
const E=(v,n,cap)=>{
 const A=v.slice().sort((a,b)=>b-a),B=Array(n).fill(0);
 function go(i){
  if(i===A.length)return true;
  const seen=new Set();
  for(let j=0;j<n;j++)if(B[j]+A[i]<=cap&&!seen.has(B[j])){
   seen.add(B[j]);B[j]+=A[i];if(go(i+1))return true;B[j]-=A[i];
  }
  return false;
 }return go(0);
};
let seed=579472;
const R=n=>(((seed=(Math.imul(seed,1664525)+1013904223)>>>0)>>>8)%n);
for(let i=0;i<4096;i++){
 const k=1+R(8),j=1+R(k),m=1+R(4),c=1+R(20),a=Array.from({length:k},()=>R(27));
 let any=false;for(let x=0;x<1<<k;x++){
  const b=a.filter((_,i)=>x>>i&1);if(b.length===j&&E(b,m,c)){any=true;break;}
 }
 if(any!==E(a.slice().sort((a,b)=>a-b).slice(0,j),m,c))throw Error("monotonicity");
}
let I=0,M=200000;
for(let i=0;i<M;i++){
 const x=(i+.5)/M, q=1/(1+Math.max(x,1-x))-.5;
 I+=3*q*q/(1+x)**2/M;
}
const exact=1/27+Math.log(2)/9;
if(Math.abs(.125-I-exact)>1e-9)throw Error("integral");
console.log({checks:4096,exact,numerical:.125-I});
```
