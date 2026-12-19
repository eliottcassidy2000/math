# Full-speed public singleton fronts beyond binary elementary rules

Extend [Hardy's all-rules frontier census](https://github.com/eliottcassidy2000/math/blob/f982b4e39759fb7db1d554dd50b1a127a422d83f/research/hardy-all-elementary-rules-singleton-frontier-eligibility.md) in two directions. Only the public singleton's *outermost* cell is counted, not the moving strip behind it or any fixed spatial column.

## Any binary radius, without fixing the background

Choose a binary radius-R truth table uniformly, R≥1. A singleton sits in an otherwise zero initial row. Its right front remains at position Rt every tick, different from the evolving uniform background, with probability 3/8. Both fronts remain at full speed with probability 5/32. If the truth table has V=2^(2R+1) entries the exact counts are 3·2^(V−3) and 5·2^(V−5), independently of radius apart from the total number of rules.

There are three relevant background clocks: fixed zero, zero going to fixed one, and alternating zero/one. If zero is fixed, the full right edge asks for one extra specified output on the row with only the far-left input 1; both edges ask for two. Under either other clock, the two homogeneous outputs are specified and each requested edge specifies two more rows, one per background value. The deviation in an alphabet of size two is forced to be the complement of the background, so these conditions are also sufficient. When R≥1, the two homogeneous rows and the four extreme-deviation rows are all distinct. The probabilities are therefore 1/4+2/16 and 1/8+2/64. In particular the binary counts 96 and 40 were not a feature of radius one.

## Any alphabet on a fixed background

Take q≥2 symbols, a distinguished background 0, and a public singleton of any fixed nonzero symbol. Choose a radius-R rule uniformly conditional on f(0,...,0)=0. The probability a given outer front survives at full speed is

    p_q = 1 − Σ_(k=1)^(q−1) (q−2)_(k−1)/q^k,

with the falling factorial convention. The left and right events are independent, so the probability both fronts survive at full speed is p_q². The reason is that at the outermost right cell the only possibly deviating input is the far-left slot. Thus its successive symbols follow the random map a↦f(a,0,...,0), with zero fixed. The analogous left map uses the far-right slot. Their nonzero-domain truth table rows are disjoint; only the already fixed all-zero row is shared. Once an outer symbol reaches zero, finite propagation prevents it from regaining that outer light-cone ray.

To hit zero first at step k, choose k−1 distinct intermediate nonzero symbols other than the initial one; the k fresh output choices each cost 1/q. Repetition before zero makes its eventual cycle avoid zero. For completeness, if the first repetition is at step j and goes back to position i∈{0,…,j−1} of the visited sequence, with zero avoided, its unconditional probability is (q−2)_(j−1)/q^j for each i. This gives the joint transient i and period j−i law of the surviving *outermost symbol*. It does not assert a period for the interior strip.

As q grows,

    1−p_q ∼ sqrt(π/(2q)).

Indeed the kth summand is q^−1 times ∏_(l=2)^k(1−l/q). At k=x√q this product tends to exp(−x²/2), and it is bounded by exp(−(k(k+1)/2−1)/q). A dominated Riemann sum gives the constant. The two fronts therefore both survive with probability 1−sqrt(2π/q)+o(q^−1/2) in the fixed-background ensemble. That birthday loss is a random truth-table count, not an independence or randomness claim for the actual Rule 30 center.
