# The carrier-A boundary keeps the whole clock

This sharpens the [nonnegative conductor](https://github.com/eliottcassidy2000/math/blob/84932bb0b3685155c52c27d6cbf8d2acbdd2bfd3/research/septenary39-order21-carrier-392-exact-conductor-302.md) and the [all-bank period](https://github.com/eliottcassidy2000/math/blob/df5b0784b121f8a086e57546b53001b7c3345be6/research/septenary392-order21-ehrhart-exact-two-billion-period.md). For the named 392-row carrier with order-21 symmetry, every scale from **314** admits a bank using every row. Scale **313** admits a bank but none with full support. The banks omitting at least one row, counted separately, already retain the whole period **1,971,122,580** in degree one.

## Exact full-support conductor

Reuse the published 24 coefficient triples (a,b,c), and require ad+bu+cv>0 rather than >=0. Enumerate u=4d mod 12 and v=17u+296d mod 480 in [0,d]; the six vertices give those bounds. The first feasible full-support scales in order modulo 16 are:
```
[16,321,274,147,100,325,278,151,136,329,282,235,76,317,286,175]
```
For each d in 1..329, the two nested progressions above and 24 strict integer tests suffice to replay this table. The scale-16 full-support witness has (u,v)=(4,4). Adding it retains full support and provides every later scale in each residue. The largest minimum is 329, giving largest missing scale 329−16=313. This is a support statement, not a claim about distinct banks outside this carrier.

## The lost banks alone have minimal period 1,971,122,580

For d>0, the omitted-row banks are exactly the lattice points on the boundary of the published rational hexagon. Write r_i for its cyclic lifted primitive rays (coordinates d,u,v) and h_i for their heights. Each closed edge cone uses two consecutive rays. Its generating numerator N_i counts lattice points of the half-open fundamental parallelogram, graded by height. With B(0)=1, the boundary generating function is
```
B(z) = 1 + sum_i N_i(z)/((1-z^h_i)(1-z^h_(i+1))) - sum_i 1/(1-z^h_i).
```
Every closed edge is counted once and every vertex counted twice before subtraction. At the origin edge and vertex terms cancel, requiring the initial 1. B is the boundary Ehrhart quasipolynomial (the closed count minus the interior count for d>0); at d=0 the closed-minus-interior Ehrhart expression instead evaluates to zero. Counting the degenerate boundary as one adds a constant to the generating function and does not change any pole or any period on positive scales. It grows at most linearly.

The six parallelogram totals in cyclic order are 4,243,5,1,3,2. Use the two-ray exact loop in the linked all-bank certificate, now for consecutive ray pairs, to produce N_i. Multiply B by the common denominator and evaluate in the same finite fields. The rows below are [order, prime, root, combined boundary numerator]:
```
[[60,61,2,29],[2412,7237,8,5589],[1629,3259,9,2156],[84,337,227,156],[135,271,36,50],[258,1033,625,460]]
```
Every residue is nonzero, so all six primitive pole orders survive. The common denominator gives the reverse divisibility bound on period. This isolates the period in the omitted-row count itself: border effects are not necessarily simpler than the whole counting problem. In the Gilbreath analogy the transferable point is to count boundary contacts as their own process rather than assuming a stable interior makes their clock short; the hexagon is not a model of actual primes.
