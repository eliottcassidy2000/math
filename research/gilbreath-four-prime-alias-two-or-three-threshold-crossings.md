# Two or three threshold crossings for the literal four-prime alias

Take the [actual-prime alias](https://github.com/eliottcassidy2000/math/blob/1346c4031392741fd36523c1b06240abc63f8be2/research/gilbreath-clean-prime-two-moment-alias-clearance-reversal.md) with banks A={743,761,3037,14207}, B={617,1181,1831,21727}. Apply them separately after any common Poisson-binomial prefix, with generating polynomial P, that can leave at least three live sites. Across increasing thresholds k, the difference of probabilities of at most k survivors changes sign **either two or three times** (ignoring zero entries). The exact gate for three is

    4·Pr(prefix count = 4) > 16407·Pr(prefix count = 3),

when the probability of 3 is positive. If the probability of 3 is zero, there are three crossings (the prefix support must then start at 4 or higher). Equality in the gate gives two. Notably a deterministic three-site prefix yields two, and a deterministic prefix of four or more sites yields three.

## Proof

For rates x=1/(p−11), let D(t)=∏(1−tx). In falling-factorial coordinates the literal difference is proportional to

    D_A(t)−D_B(t) ∝ 16407·(t)_3+(t)_4

with positive proportionality. This identity can be checked from equality at 0,1,2 and the two remaining evaluations:

```js
const A=[743,761,3037,14207].map(x=>BigInt(x-11))
const B=[617,1181,1831,21727].map(x=>BigInt(x-11))
const prod=x=>x.reduce((r,s)=>r*s,1n)
const F=t=>prod(A.map(x=>x-t))*prod(B)-prod(B.map(x=>x-t))*prod(A)
if([0n,1n,2n].some(t=>F(t))||16407n*(F(4n)-4n*F(3n))!==4n*F(3n))throw Error("alias")
```

From the [derivative conversion](https://github.com/eliottcassidy2000/math/blob/379776c86db9e5f69587931f07e499c73de732e3/research/gilbreath-tight-moment-alias-exact-threshold-crossings.md), the signed cumulative polynomial is, up to a nonzero scalar,

    (z−1)² H(z),    H(z)=16407 Q(z)+(z−1)Q′(z),   Q=P⁽³⁾.

All roots of Q are real nonpositive. If it is constant, H is constant. Otherwise interlacing gives a root of H between each consecutive pair of distinct negative roots of Q (with multiplicities handled by a limit) and the remaining root lies between the largest root and 1. More directly, on (0,1), H vanishes exactly when (1−z)Q′/Q=16407. The left side is strictly decreasing from Q′(0)/Q(0) to zero; if Q has a root at zero the starting value is infinite. Thus H has exactly one positive root iff the gate above holds. At equality the extra root is zero and is not counted. For precision at multiple roots, a root of multiplicity m in Q persists at multiplicity m−1 in H, and the logarithmic derivative gives one root in each open gap and one to the right of the last root before 1. This explicitly accounts for all roots and avoids a limiting strictness assumption.

As all roots are real, Descartes' sign count is exact. The two fixed positive roots at 1 produce two changes; the extra positive root adds the third. The ratio at zero is P⁽⁴⁾(0)/P⁽³⁾(0)=4Pr(4)/Pr(3). This proves the promised complete threshold classification for the literal alias. A mixed active prefix need not be real-rooted, and the gate need not apply there. This is still a clean CRT comparison, not a statement about prime frequency.
