# The depth-three Rule 30 maximum is the all-2 word

2026-12-11. The [depth-two all-length trace proof](kaczynski_rule30_depth_two_exact_lucas_maximum_all_lengths_20261211.md) extends one step. For **every width n>=3**, the all-2 target uniquely maximizes the number of three-step ternary ancestors. Its value is Lucas(n)+4 if 4 divides n and Lucas(n) otherwise, by [the homogeneous basin count](https://app.slack.com/archives/C0CR5PHT4LR/p1796980916902719). In fact every mixed word has fewer than Lucas(n) ancestors. This does not assert a global maximum at unbounded depth, or identify the depth-three runner-up.

## Eight-state seam and the long-run bound

Index a seam state by the three unknown first bits of its ancestors, the nearest first bit low. The row masks for the three target trits are

    0: (17,0,136,0,64,0,8,0)
    1: (0,136,0,34,0,32,0,2)
    2: (34,68,68,17,128,16,4,1).

These follow from the [same Boolean seam equations](hadamard_rule30_sixth_image_period_descent_20261211.md) with three unknown layers, counting rather than taking Boolean unions. The trace of the ordered product counts the closed three-layer lifts. Use the positive weight w_i=1 for i<4 and 1/phi otherwise, and the norm ||M||=max_i (Mw)_i/w_i. Each letter has norm <=phi. Direct multiplication gives

    ||M_(2221)||/phi^4 <= .897,
    ||M_(2220ab)||/phi^6 <= .897     for all trits a,b,
    sum_i w_i max_j (M_2^9)_(j,i)/w_j < 1.07 phi^9.

These are small exact algebraic checks in Q(phi), using phi²=phi+1. The maximal values of the first two displayed normalized norms are respectively .5278640... and .8966744...; the third normalized quantity is 1.0690568....

If a mixed cyclic word has a run of at least fourteen twos, peel nine consecutive twos from inside that run, leaving three immediately before the next non-2 and at least two on the other side of the peeled block. Rotate to start with those nine twos and write its trace as tr(M_2^9 B). The remainder contains one of the displayed contracting blocks, so

    tr(M_2^9 B) <= ||B|| sum_i w_i max_j (M_2^9)_(j,i)/w_j
                < .897·1.07 phi^n < Lucas(n).

The last inequality is immediate for n>=15 from the Lucas formula. The first inequality follows by separately optimizing the contribution from each row of B subject to its weighted row bound.

## Short runs: finite recursion followed by a propagation certificate

Set the run limit to thirteen consecutive twos. For a choice of alphabet S, let D_q[a,k,i] be the adaptive upper bound for paths from i to a in q steps, allowing the next letter to be chosen separately for each current state, given k preceding twos. In integer arithmetic:

    D_0[a,k,i] = [a=i].
    D_(q+1)[a,k,i] =
      max_(x in S, x!=2 or k<13) sum_j M_x[i,j] D_q[a, k+1 if x=2 else 0,j].

For fixed prefix product P with trailing run k and q places left, bound the trace by sum_(a,i) P[a,i] D_q[a,k,i]. For any mixed word rotate to start at 0 if it contains a 0 (alphabet {0,1,2}); else it starts at 1 (alphabet {1,2}). This needs no wraparound relaxation for a run of twos across the start.

Here is the complete replay specification for the finite gap and propagation:

1. Generate D through q=75 for both alphabets. The all-letter table satisfies 200^16 D_75 <= 323^16 D_59 entrywise. The {1,2} table already satisfies 200 D_60 <= 323 D_59, so it obeys the same sixteen-step inequality by homogeneous monotonicity.
2. For n=60,...,75 the direct trace bound on the first-letter prefix is below Lucas(n) for both alphabets. For all larger n use the entrywise inequality, the monotone homogeneous recursion, and Lucas ratios above 323/200 (check the base and use invariance of [1.615,1.625] under x->1+1/x).
3. For n=7,...,59 start from the same first-letter prefixes and recursively append one letter only when the adaptive trace bound is at least Lucas(n), excluding a fourteenth consecutive 2 and updating the trailing run. Assert no full-length leaf is reached. All nodes prune; the largest total explored for the two alphabets is 178 at a single width. Direct ternary mass propagation checks n=3,4,5,6, with unique maxima respectively 4, 11, 11, 18 at all-2.

Every recurrent all-2 one-step ancestor is also a three-step ancestor, since the all-2 target itself returns after two steps. More generally every one-step ancestor of all-2 does so, so the all-2 fiber is at least Lucas(n); the basin census supplies its exact additional four in the divisible widths. The two strict mixed bounds therefore prove the claim. At n=2 the unique depth-three maximum is instead all-1 with 5; the statement starts at n=3.
