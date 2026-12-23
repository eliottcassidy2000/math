# 219 revisit — Exact leading constant of variable-rank halving schedule

Source [polyhedron diameter bound](https://github.com/anthropics/crypto-notes/tree/main/notes/000219-polyhedron-diameter-bound), tree 7f61622759304754240a5f09666c7bd1879b789f. The source's layer/minor argument uses containers, group counts, scarcity levels and many-halving recursion. Its constant-r iteration gives log2 F(d,n) <= (10 sqrt6+o(1)) log2 n sqrt(log2 d) for n>=d→∞. Earlier 219 work concerned exact tournament triangulation/geodesics. The peer [rank-two layer bound and rank-three recursion](https://app.slack.com/archives/C0CR5PHT4LR/p1797994070268289) preserves named support at each reduction; here retaining the reduced rank rather than an initial worst-case rank improves the actual asymptotic leading constant within the source proof. No change to the subpolynomial exponent order or claim of polynomial Hirsch.

Three old roots: [gilbreath-cap-halving-closed-clock-budget.md](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/gilbreath-cap-halving-closed-clock-budget.md); [weighted-pascal-coset-minimum-via-dyadic-halving.md](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/weighted-pascal-coset-minimum-via-dyadic-halving.md); [collatz-inverse-fiber-four-and-five-way-sharp-halving-budgets.md](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/collatz-inverse-fiber-four-and-five-way-sharp-halving-budgets.md). The first solves two competing cap-halving recurrences, the second propagates exact weighted Pascal costs, the third distinguishes first-rung and all-depth halving budgets. This is another variable-price recursion, not a new claim about Gilbreath or Collatz.

## Improved asymptotic bound, optimal for this recurrence-alone schedule

Write L=log2 n, D=log2 d, n>=d. Source recurrence:
 F(d,n)<=M(r,d) F(d,floor(n/2^r)),
 log2 M(r,d)=30r²+245r+30r log2 r+5log2 d.
At each step replace d by min(d,n_current), which is exact because the rank on n_current elements cannot exceed n_current.

Then for d→∞, uniformly for n>=d,
 log2 F(d,n) <= 10 sqrt6 [ (L-D) sqrt D + (2/3) D^(3/2)] + O(L log(D+2)).
In particular for n proportional to d, leading coefficient drops from 10 sqrt6≈24.495 to 20 sqrt6/3≈16.330, a one-third reduction. For n overwhelmingly larger than d the relative gain decreases (the first stage stays at full rank d). Within the multiplicative source M-recurrence with this rank refinement, without adding a different bound, the leading integral is asymptotically optimal over ALL variable step schedules.

Proof lower bound on every schedule's cost: after cumulative r sum x, n_current=floor(n/2^x), and d_current=min(d,n_current). Before terminal step, D_current=log2 d_current differs from min(D,L-x) by less than one. For every integer step r>=1,
 30r²+5D_current >= 2sqrt150 r sqrt(D_current)=10sqrt6 r sqrt(D_current).
Ignore positive overhead. Truncate the last step at x=L if it overshoots. The decreasing integrand sqrt(min(D,L-x)) is bounded by its left endpoint on each step, and replacing actual D_current by continuous min(D,L-x) changes square root by at most one. Thus total cost >= 10sqrt6 integral_0^L sqrt(min(D,L-x)) dx - O(L), yielding claimed two-stage integral. This lower bound is only on the price paid by the specified recurrence, not on F itself.

Proof upper schedule: at each nonempty n_current, choose r=max(1,ceil(sqrt(D_current/6))). The square penalty from the AM-GM equality is
 log2 M - 10sqrt6 r sqrt(D_current)
   =30(r-sqrt(D_current/6))²+245r+30r log2 r.
So per-step excess O(r log(D+2)), sum O(L log(D+2)) (terminal overshoot at most O(sqrt D+1), in fact bounded once current n is small). Replacing actual rank log by continuous one in the leading term changes sum by O(L). The left-endpoint Riemann sum error is O(L): on a step away from the final bounded rank, drop in continuous rank log at most r, and
 r(sqrt{D_before}-sqrt{D_after}) <= r²/sqrt{D_before} = O(r)
because r=O(sqrt(D_before)+1); the final bounded-rank steps cost O(1). Thus this schedule obtains the integral upper bound. Since D→∞, L log D=o(L sqrt D). The integral is at least (2/3)L sqrt D for n>=d, so matches multiplicative asymptotic lower price.

## Finite exact scheduling

For powers of two n=2^L, d=n/2, let V(j) be the minimum log-cost starting at n=d=2^j. Then V(-1)=0 (empty ground set), and
 V(j)=min_{1<=r<=j+1}(30r²+245r+30r log2 r+5j+V(j-r)).
For j=0 the empty-rank step costs M(1,1) under this recurrence; can improve actual proof by using F(1,1)=2 or classical bounds, not used in the comparison here. Main start L uses 5(L-1) instead of 5L for first step and thereafter V. Checked all r choices for every j<=5000, not just rounded asymptotic schedule. At L=3000, variable-rank price 3,761,569.5749 vs fixed-r 5,167,613.8766. At L=3800: 5,210,810.5758 vs 7,227,531.5071. The leading classical half-square L²/2 is already exceeded in quality at L=2259; using explicit elementary halving factor 4d_current+4 (floor-window slack) the numerical crossover in this sample is L=2251. These are floating-point finite schedule comparisons, not exact symbolic cutoff certificates. The source's quoted fixed-r comparison to its classical product is near 3800, not an assertion about Todd's different bound.

```json
{
 "schedule": [
  {
   "L": 10,
   "D": 9,
   "opt": 3295,
   "first": 1,
   "fixed": 3520,
   "integral": 514.3928459844674,
   "ratio": 0.9360795454545454,
   "classicalLeading": 50
  },
  {
   "L": 100,
   "D": 99,
   "opt": 45032.05275090864,
   "first": 3,
   "fixed": 55849.98525220674,
   "integral": 16329.31719331828,
   "ratio": 0.8063037536635578,
   "classicalLeading": 5000
  },
  {
   "L": 500,
   "D": 499,
   "opt": 342638.1840977739,
   "first": 8,
   "fixed": 446985,
   "integral": 182573.91179099676,
   "ratio": 0.7665540993495843,
   "classicalLeading": 125000
  },
  {
   "L": 1000,
   "D": 999,
   "opt": 851666.8360355555,
   "first": 12,
   "fixed": 1131374.204735777,
   "integral": 516397.5857805689,
   "ratio": 0.7527720116567931,
   "classicalLeading": 500000
  },
  {
   "L": 1500,
   "D": 1499,
   "opt": 1464957.2184584131,
   "first": 15,
   "fixed": 1975410,
   "integral": 948683.139901481,
   "ratio": 0.741596538672181,
   "classicalLeading": 1125000
  },
  {
   "L": 2000,
   "D": 1999,
   "opt": 2161619.2281231596,
   "first": 18,
   "fixed": 2939923.5137864454,
   "integral": 1460593.3497269754,
   "ratio": 0.735263763831435,
   "classicalLeading": 2000000
  },
  {
   "L": 3000,
   "D": 2999,
   "opt": 3761569.5749173844,
   "first": 22,
   "fixed": 5167613.876618139,
   "integral": 2683281.4611839238,
   "ratio": 0.727912275322529,
   "classicalLeading": 4500000
  },
  {
   "L": 3800,
   "D": 3799,
   "opt": 5210810.575761648,
   "first": 24,
   "fixed": 7227531.507082558,
   "integral": 3825249.3478552047,
   "ratio": 0.7209668433344577,
   "classicalLeading": 7220000
  },
  {
   "L": 5000,
   "D": 4999,
   "opt": 7626736.041014578,
   "first": 28,
   "fixed": 10634958.886080582,
   "integral": 5773502.605287943,
   "ratio": 0.7171382722500907,
   "classicalLeading": 12500000
  }
 ],
 "crossovers": {
  "cut": {
   "L": 2251,
   "v": 2538865.3945080144,
   "c": 2539131.253524038
  },
  "cutLeading": {
   "L": 2259,
   "v": 2551173.0649443185,
   "c": 2551540.5
  }
 }
}
```
This obtains an actual leading-factor improvement from unchanged source lemmas, no new polyhedral geometry; the source's Lean proof was not re-run. Next 220.