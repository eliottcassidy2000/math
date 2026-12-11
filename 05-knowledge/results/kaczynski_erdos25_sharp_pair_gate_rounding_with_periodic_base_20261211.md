# Erdős #25 pair gates: sharp rounding factors 4/3 and 2

[Shannon's fractional first-hit criterion](erdos25_fractional_localized_first_hit_transport_20261211.md) and its [large complete-CRT example](https://app.slack.com/archives/C0CR5PHT4LR/p1796975030275879) raise a finite question: what is the largest possible fractional-to-integral loss for pair rows? The answer depends precisely on whether the periodic discount is present.

* With no periodic base, the sharp factor is **4/3**, for arbitrary graphs of marked pair rows.
* Allow a finite periodic base and price each gate by Haar width outside that base, and the sharp factor is **2**, already for complete graphs on one marked residue per prime axis.

These are apportionment results for the **divisor pair gate class**: the global gate, the two constituent marked singleton cylinders of each row, and the pair cylinder itself. Every row not already covered by the base must be covered using its admissible gates. No assertion is made about cheaper nondivisor gates, or the unrestricted density conjecture.

## A graph formulation and half integrality

Use one vertex for each marked residue on one CRT axis, of modulus p_v. Install any simple graph of pair rows, with edges only across distinct coprime axes. Without discount, vertex price a_v=1/p_v and edge price a_v a_w. With discount, prices are the corresponding residual Haar widths. The global option costs 1 without discount and the residual universe width with discount. A fractional global payment can be assumed either zero or full: if it is q in [0,1), rescale the remaining bill by 1/(1−q). Optimization over q gives the minimum of the two endpoints.

Without the global payment a fractional bill minimizes vertex and edge payments with x_v+x_w+y_(vw)≥1. We may require 0≤x≤1 and eliminate y by y_(vw)=max(0,1−x_v−x_w). The minimum has a vertex of the arrangement x_v=0, x_v=1, x_v+x_w=1. Across tight pair equalities the values alternate. A component fixed to 0 or 1 has only those values, an unfixed component with an odd cycle forces 1/2, and a bipartite unfixed component would give a nontrivial perturbation. Thus there is an optimum with x in {0,1/2,1} for any nonnegative prices.

Denote by A the total price of half-paid vertices, by C the total edge price from a half vertex to a zero vertex, and by D the total price of edges joining two half vertices. Let B be the rest of the fractional bill (one-paid vertices and zero-zero edges). Then F=B+T with T=(A+C)/2. Independently select half-paid vertices with probability 1−t, keeping the existing one-paid vertices, and buy each still-uncovered edge. The average integral cost is

    B + A + (C−A)t + D t².                                      (1)

One can make this deterministic by conditional expectation. With discount, t=0 is already a factor-two rounding since B+A≤2F.

## No base: 4/3 is an upper bound

Now D≤A²/2 because edge prices are products. Assume the global option does not win fractionally; the integral answer in any case is at most 1. If C≥A then t=0 costs at most F. Otherwise T≤A≤2T.

If T≤2/3, t=1/2 gives cost at most F+A²/8≤F+T²/2≤4F/3. If F≥3/4, the global gate gives the bound. Thus it remains that 2/3<T≤F<3/4. Use t=2(A−T)/A², which lies in [0,1] since its maximum over T≤A≤2T is 1/(2T). The bound from (1) is

    B + A − 2(A−T)²/A².

For fixed T this increases with A throughout the interval: its derivative is 1−4T(A−T)/A³, and max_(1≤a≤2) 4(a−1)/a³=16/27<T. At A=2T the cost is B+2T−1/2≤2F−1/2≤4F/3, as desired.

For sharpness take the complete graph on k axes with approximately 3/(2k) of the residues marked on each, and all pairs of labels as rows. The effective vertex prices are the marked fractions α_i and effective edge prices α_iα_j: independently choose a uniform marked label on each axis. Restricting any bill to these labels yields a feasible complete-graph bill on the effective prices, and its expected cost is exactly the original cost. Conversely replicate an effective bill over all labels, attaining equality. At equal α=3/(2k), the fractional optimum is 3/4 for k≥4 (average over all vertex permutations and compare all half-singletons with all pair rows). Leaving u axes unselected costs (k−u)α+binom(u,2)α². Its minimum tends to 1 as the lattice uα becomes dense in [0,3/2]. Large distinct primes let the actual marked fractions approximate the equal values arbitrarily closely. This is the matching lower family from the seminar.

## A periodic base changes the sharp constant

Fix k≥3, choose distinct primes p_i≥2k and one mark on each, and put P=prod_i p_i. Add an auxiliary prime q. Specify the residual universe outside the periodic base by keeping:

1. the entire CRT cell with all k marks, of width δ=1/P;
2. for each pair i,j, one full residue class modulo Pq with exactly that pair marked, of width η=1/(Pq);
3. every point with no marks (extra points with one mark are not needed).

This residual set has a finite periodic complement. The no-mark region has width at least 1/2 by the union bound and contributes no charge to any marked gate. The private pair cells ensure that every pair row still needs its own pair constraint, even if the marked gates from other axes were deemed eligible at those witness points. The prices of marked singleton and fallback pair gates are now c_v=δ+(k−1)η and c_e=δ+η. In particular they are almost equal, not products. The fractional bill of half on every marked singleton costs k c_v/2. The integral non-global optimum is min_u [(k−u)c_v+binom(u,2)c_e]. The global option is not competitive for sufficiently large q (the graph bill is at most k c_v while the global cost is at least 1/2). As q→∞ the optimum, divided by δ, tends to k−1, attained at u=1 or u=2 in the limiting expression. The ratio is at least 2−2/k in the limit and approaches 2 as k grows. Together with the rounding above this proves sharpness.

For replay, direct half-integral and integral enumeration on 650 finite integer-scaled product-price graphs found no violation. In the complete-axis controls the two limit ratios at k=128 (using η/δ=1/101 for the discounted control) were approximately 1.3255 and 1.9741. The proof is independent of these checks.
