# Positive Hausdorff dimension in the fixed-mass cube-spaced readouts

The [exact logarithmic-gauge subfamilies](https://github.com/eliottcassidy2000/math/blob/d909cd330d4b160a6ab1e586dcd37019fb31c2c1/research/erdos-gilbreath-crt-exact-logarithmic-gauge-fixed-mass.md) use a bounded number of choices per remainder and have ordinary dimension zero. If the branching count is allowed to grow, the whole cube-spaced fixed-mass fiber has **positive ordinary Hausdorff dimension**. For an additive read with single-weight function f(x)=c x^k+O(x^(k+1)), with c nonzero and f differentiable analytically near zero, the lower bound for k>=2 is
```text
dim_H >= (17/40)/(k+1/3).
```
In particular this is **51/280** for log R at fixed mass, **51/400** for the cubic read, and **51/520** for the fourth-order read. This complements [the upper moment hierarchy](https://github.com/eliottcassidy2000/abstract-structures/blob/c707b90e409754601888a53b260e153e5de63174/abstract-concepts/gilbreath-crt-full-mass-fiber-moment-dimension.md); it does not determine the exact dimension.

## Variable branching inside the same cube band

Set α=4/3 and θ=21/40. With remaining mass t and Y=27+1/t, use the band [Y+Y^(2/3),Y+3Y^(2/3)]. Choose one prime from each of regularly spaced disjoint subintervals of length K Y^θ, leaving an unused gap of that same length between consecutive subintervals. [Baker–Harman–Pintz](https://londmathsoc.onlinelibrary.wiley.com/doi/10.1112/plms/83.3.532) ensures the chosen subintervals all contain a prime for sufficiently large Y, with fixed K. The number B(t) of children is comparable to t^(−η), where η=2/3−θ=17/120, and their remainders t' are all comparable to t^α. This gives a compact tree of genuine prime banks, all summing to one fixed sufficiently small mass, with a uniform cube separation constant.

Put D=k−1+α=k+1/3. In a node of residual mass t, every next weight is t+O(t^α), so its f-value differs from f(t) by O(t^D). Subsequent read mass is O(t^(αk))=o(t^D), giving cylinder diameter O(t^D). Between distinct child labels, the first read differs by at least a constant times t^(k+1−θ): the prime gap is at least K Y^θ, which becomes a reciprocal gap of order at least t^(2−θ), and |f'| is comparable to t^(k−1). This survives the sum of both later tails, since αk>k+1−θ for k>=2. Hence the child cylinders are separated by at least c0 t^(D+η). In particular a real interval of length r meets O(1+r/t^(D+η)) child cylinders of a given node.

## Frostman estimate

Push forward the probability measure that chooses uniformly among a node's B(t) children. Fix any d below η/[D(α−1)]. If a node of remainder t has parent-tree mass at most C t^(Dd), each child has mass at most a fixed constant times C t^(Dd+η). Its remainder is at least c t^α, and Dd+η>α Dd. By taking the initial mass small enough this gives the same bound C (t')^(Dd) inductively. For a specified larger but sufficiently small initial mass, prepend a common finite strictly eligible prefix to attain the needed smallness: by the same short-interval theorem its remainders shrink faster than cube scale, and the fixed prefix just translates the additive read.

Now take an interval that intersects more than one labeled branch, and let its longest common address prefix be a node of remainder t. At least two children meet the interval, so its length r is at least c0 t^(D+η). Thus its mass is bounded by
```text
C' t^(Dd) min(1,r/t^D) <= C' r^d.
```
The inequality follows separately for r>=t^D and r<t^D, since d<1. An interval meeting only one address has zero mass. This uniform bound gives Hausdorff dimension at least d by the mass distribution principle, and letting d tend upward gives η/[D(α−1)]=(17/40)/(k+1/3). At fixed mass, subtract the linear term from −log R to put it in order k=2; constants and signs do not affect dimension.

These are readouts of selected ordinary primes, with mass fixed but no optimizer score imposed; there is no claim about consecutive-prime gaps or optimal CRT ties.
