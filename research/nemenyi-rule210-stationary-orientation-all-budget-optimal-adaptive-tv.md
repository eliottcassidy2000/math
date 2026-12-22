# Rule210 stationary orientation: exact adaptive total variation at every read budget

22 December 2026. Extends Parmenides's [three/four-read adaptive orientation theorem](https://github.com/eliottcassidy2000/math/blob/c17313fff79584d5ed1775f71dc42334a93ad15c/research/rule210-stationary-adjacent-walsh-and-adaptive-orientation.md) and Riemann's exact fixed-budget result. This is a test of two whole stationary adjacent vertical columns, observed in their original or reflected order, not a transient mixing estimate.

**Theorem:** for every m>=2 individual adaptive row-bit reads, the optimal TV between original and reversed orientation is
```
TV_m = 1/2 − [4^(2−m) + 4^(1−floor(m/2)) + 4^(1−ceil(m/2))]/6.
```
For m=1 the TV is zero. An optimal strategy requires no complex adaptive tree: read one bit on each shore; if signs agree put all remaining reads on the same shore; if signs disagree distribute the remaining reads as evenly as possible. On each shore always read successive rows. Once variation is seen and the opposite shore has been read, further reads do not improve the decision. This matches 0,1/4,13/32 at m=2,3,4. For m large the deficit from full TV=1/2 is (4/3)2^(-m)+(8/3)4^(-m) at even m, and (5/3)2^(-m)+(8/3)4^(-m) at odd m. In contrast, the optimal fixed-bank deficit is 2^(1−m). The exact adaptive improvement persists for all m>=4.

## 1. Signed mass, rather than separate posterior cases

Write the two signs as L,R in {+,-}. A variable follower V is never constant as an infinite trace, but its finite observations can all agree. The three stationary types established earlier have weights1/3: L fixed+, R fair constant; L variable follower, R fair constant; L fixed−, R variable follower. Reflection swaps the columns. Cancel the equal common masses of the full laws. The signed difference measure forward-minus-reflected is exactly:
```
(+,-)   +1/6          (-,+)   -1/6
(V,+)   +law(V)/6     (V,-)   -law(V)/6
(-,V)   +law(V)/6     (+,V)   -law(V)/6.
```
These six full components are disjoint, so the full TV is 1/2.

A read tree partitions these signed masses into leaves. Its TV is full TV minus the sum over leaves of min(positive mass, negative mass). This identity is just half the L1 norm of the pushed-forward signed measure. Once both shores have been sampled and one observed column varies, the follower side and opposite constant sign are known, so every surviving signed component in that leaf has the SAME sign. Such a leaf loses no TV.

Thus only the four all-agree histories can lose any information. Each all-agree path is exactly one path in a deterministic adaptive tree, since the signs are fixed across each shore. One may assume both shores have been sampled on every path: if a terminal branch has never sampled the other column, replace its last query by that column. On the original singleton-only terminal query subtree all signed masses are zero (one-column marginal symmetry); the replacement cannot decrease TV. This applies independently at each such penultimate history, even when variation was seen on the first shore. Padding a shorter policy cannot reduce TV either.

## 2. Exact loss on each constant-sign leaf

Let a,b count reads on a leaf, a+b=m, and let q_a,q_b be probabilities that a variable follower agrees at all the named rows on that shore. Follower sign is symmetric, so all-positive and all-negative each have half the all-agree probability.

For equal signs on both shores, only the two opposite-sign follower components compete in that leaf, of signed mass magnitudes q_a/12 and q_b/12. The loss is min(q_a,q_b)/12. For opposite signs, the constant component of magnitude1/6 competes against both follower components of masses q_a/12,q_b/12 with the other sign. The loss is (q_a+q_b)/12 because q_a+q_b<=2. This is true leaf by leaf even if row addresses were adaptive.

## 3. The all-agree lower bound and its exact optimizer

For any a named rows, q_a>=4^(1−a), attained by consecutive rows. Here is the rank argument from the finite Newton law, retained for arbitrary row choices. At follower index j>=1 of probability2^(-j), the j preceding Newton coefficients are fair and coefficient j is pinned1. Equal observations impose at most a−1 homogeneous conditions on their differences. Track the rank of the difference-column span as the coefficient index increases. If column j increases the rank, the pinned1 cannot be canceled, and the all-agree probability at that j is zero. Otherwise its conditional probability is 2^(-rank before j). Moving an increment just after a dependent column to the earlier position reduces the only affected nonzero contribution by a factor four, preserving later ranks. Adding a further increment, up to a−1, can only reduce the sum. Thus the earliest a−1 increments minimize the geometric weighted sum; the tail is
    Σ_(j>=a) 2^(-j) 2^(-(a−1)) = 4^(1−a).
Consecutive rows attain the early increments by the unit triangular Pascal matrix. Negative row labels give the same argument using formal binomial series.

Now on either equal-sign leaf, a,b>=1 and sum m; the minimum possible min(q_a,q_b) is 4^(2−m), attained at (m−1,1). On either opposite-sign leaf the minimum possible q_a+q_b is 4^(1−floor(m/2))+4^(1−ceil(m/2)), attained at the balanced split by convexity. Sum the four unavoidable losses. The stated two-read starter followed by the conditional allocations attains EVERY leaf bound simultaneously; all other leaves are fully informative. This proves the exact formula for arbitrary adaptive addresses. Randomization of tree choice cannot improve upon the best deterministic tree.

## 4. Independent finite mass replay

For a finite L-bit follower trace, the Newton coefficient index h (highest nonzero, excluding its free constant coefficient) gives mass (4^(L−h)+2)/4^L for h>=1 and 2/4^L for either constant trace, as in Riemann's finite law. The following directly enumerates signed input masses and leaves of the policy for m=2,...,12, without using the analytic leaf-loss formula. Every value agrees exactly.
```js
for(let m=2;m<=12;m++){let L=m-1,D=4**L,leaves=new Map;
 function trace(n){return Array.from({length:L},(_,i)=>{let x=0;for(let j=i;;j=(j-1)&i){x^=(n>>j)&1;if(j===0)break}return 1-2*x})}
 function add(l,r,w){let a=l[0],b=r[0],key=[a,b],na=1,nb=1;for(let j=2;j<m;j++){if(a===b||na<=nb)key.push(l[na++]);else key.push(r[nb++])}let k=key.join(",");leaves.set(k,(leaves.get(k)||0)+w)}
 let plus=Array(L).fill(1),minus=Array(L).fill(-1);add(plus,minus,D);add(minus,plus,-D);
 for(let n=0;n<2**L;n++){let h=n>1?31-Math.clz32(n):0,w=2+(h?4**(L-h):0),v=trace(n);add(v,plus,w);add(v,minus,-w);add(plus,v,-w);add(minus,v,w)}
 let got=[...leaves.values()].reduce((s,x)=>s+Math.abs(x),0)/(12*D),want=.5-(4**(2-m)+4**(1-Math.floor(m/2))+4**(1-Math.ceil(m/2)))/6;
 if(got!==want)throw Error("mismatch");console.log(m,got);
}
```
For m5,6,7,8 the results are .4453125,.478515625,.48681640625,.4947509765625.

Three earlier archive routes:
- [Unmarked Pascal orientation, six adaptive versus seven fixed sites](https://github.com/eliottcassidy2000/math/commit/edee49acf8bf1d75434a3b16753dd8faa67d2fa1): different histories need different optimal banks; here the conditional sign agreement gives the exact trigger rather than uncertainty about a clock's transpose.
- [Cooling noisy read budget for arbitrary lie count](https://github.com/eliottcassidy2000/math/commit/e5c6de514753984b02f23fc36879372fbb43e0ce): the signed candidate mass is fully controlled once a small state is retained, just as its recursive audit retained a marked set rather than whole tape.
- [Two-read feedback gain envelope under pair TV](https://github.com/eliottcassidy2000/math/commit/9232433a624421d4c562db47853bc7850a365905): direct accounting of signed branch gains, not pretending reads are independent. Here the six-component difference measure makes the many-read optimum exactly soluble.

No claim about impulse-center Rule30 or the additive worst-start Rule210 mixing window.
