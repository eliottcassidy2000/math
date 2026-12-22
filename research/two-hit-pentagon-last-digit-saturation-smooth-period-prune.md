# Last-digit saturation prunes the all-period two-hit pentagon search

Use [the two rephasing orbits](two-hit-pentagon-sharp-period-after-rephasing.md), [the new-axis exclusions](https://github.com/eliottcassidy2000/math/blob/5bbaa776218896d2614c9b65cc20962abc61a208/research/shannon-all-period-axis-exclusion-both-pentagon-phase-orbits.md), and [Hardy's global Hall bound](https://app.slack.com/archives/C0CR5PHT4LR/p1797942725258979). The unresolved >=720 list for a completion with at most 18 guards has 35 periods for each orbit. The new test excludes 14 first-orbit cases and 5 second-orbit cases, leaving at most 21 and 30 respectively. The periods 1200,1500,3000,15360,30720 are excluded in both. This is a necessary-condition audit, not a proof that any survivors are feasible.

## Same-parent last-digit saturation

For an irredundant congruence cover of period W, suppose p^e is the maximal power of p in W. Fix a parent residue modulo p^(e−1). If any guards of full p-depth e use this parent, all p children must have at least one full-depth guard. Otherwise, fix all other prime coordinates arbitrarily and look at a child without a full-depth guard. A shallower guard must cover that point. The same guard covers the same point at every child, because its p-adic specification stops at the parent or earlier. Thus the shallower guards alone already cover the entire parent slice, making every full-depth guard there redundant. This argument needs no two-hit assumption. In this application e>v_p(60), so all p required guards belong to the budget of at most 13 additions.

## Exact capacity relaxation

Work modulo the seed period 60 and compute the seed's zero, single and double sites. For added order d let g=gcd(d,60). An added phase congruent to b mod g touches only that restriction of seed sites and contributes exactly W/lcm(d,60) times the number of seed holes in it. A residue touching a seed double site is excluded. When d=g, also exclude a class covering all seed private sites of some original guard. These are necessary phase tests only; if d>g the multiple lifts of a seed private site mean one such added guard cannot cover them all.

For the full-depth guards in one parent for prime p, the possible low prefix is a residue t modulo p^v_p(60). For any fixed t, maximize fresh capacity over at most 13 added labels, marking exactly p of them as mandatory full-depth guards whose low prefix is t. One may leave additional full-depth guards unmarked. A label of order d has three choices: skip it, add it using its unrestricted allowable maximum, or mark it (only if v_p(d)=e) using the best allowable phase b with the prescribed low prefix. The dynamic state (number chosen, number marked) is sufficient. Sum capacities without overlap correction, so this remains an upper bound. Maximizing over t, then taking the minimum over all growing axes, preserves an upper bound.

Each d receives an unrestricted prime-label cap: remove all powers of primes <=2,000,000 from Phi_d(2), and overgrant one remaining possible label per factor 2,000,001 that the residue can contain. Add actual small primes with exact order d and not among the five seed primes. Cap counts at 13. This requires no assumption about the unknown residue factors. The small-prime sieve only needs primes whose order divides 2^14·3^7·5^4, a multiple of every candidate period; recover exact order by repeatedly dividing by 2,3,5 while the order condition persists.

## Replay specification

```
periods = 60*2^a*3^b*5^c such that a+2b+4c <= 9 and period >= 720
for orbit in [(0,0,3,11,1), (0,0,6,14,1)]:
  order labels = (4,15,12,20,3)
  for W in periods:
    derive unrestricted gain[d] and restricted gain[d,p,t] from the rule above
    B = sum of the largest 13 unrestricted gains with repetition up to cap[d]
    for p with v_p(W)>v_p(60):
      U = -infinity
      for t from 0 to p^v_p(60)-1:
        dp[0,0] = 0; all other entries = -infinity
        for each of the cap[d] copies of each order d:
          dp' starts as dp
          update (i+1,s) by dp[i,s]+gain[d]
          if order and low prefix eligible:
            update (i+1,s+1) by dp[i,s]+gain[d,p,t]
          dp = dp'
        U = max(U, max over i<=13 of dp[i,p])
      B = min(B,U)
    reject W when B < 22*W/60
```

Exclusions and exact positive deficits (period:deficit):

- First orbit: 900:18, 1200:29, 1500:300, 1920:18, 2400:53, 2700:29, 3000:290, 3840:54, 4800:106, 4860:75, 7680:126, 9600:212, 15360:270, 30720:558.
- Second orbit: 1200:1, 1500:261, 3000:222, 15360:14, 30720:46.

The same-parent last-digit condition can also be applied to actual phase search nodes: a partially selected parent cannot support a single full-depth guard unless there is a live candidate on all its unused children.
