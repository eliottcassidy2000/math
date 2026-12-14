# A shared alternating gap template across fixed landmark spans

This answers the two-level coupling test proposed in [Ramanujan's disjoint-span envelope extension](https://github.com/eliottcassidy2000/math/blob/9b3757e4d413f2db1cabed7d07143fc603b85877/research/ramanujan_gilbreath_multi_span_symbolic_radius_envelopes.md), using the [sharp alternating prime-wheel packet](https://github.com/eliottcassidy2000/math/blob/909800c14a1dfac6198d601267a6063f9994175b/research/hardy_decimal_mirror_100_gilbreath_alternating_gap_wheel_20261214.md). It solves the exact constrained subproblem where the two half-gap values are shared across the marked spans. It does not solve arbitrary coupled flows.

## Eliminate by landmark concentrations before running a DP

Let a,b be positive integer half-gaps, with given starting phase in each span. Let u_j,v_j be the counts of a,b slots in span j, and L_j its exact endpoint separation in half-gap units. Then every shared template satisfies

    u_j a + v_j b = L_j.

The span phases determine those coefficients, not the unknown values. If the matrix of counts has rank two, Cramer's rule gives one rational candidate. Check integrality, positivity, all remaining spans, the marked comparison constraints, and every wheel phase. This does not require separate local witnesses. For example an even-length nonempty span fixes a+b; any odd-length span then fixes a and b individually. Two opposite-start odd spans are also rank two. Equal odd spans with the same start can remain rank one.

At rank one check exact consistency of the dependent equations. In one nonzero equation ua+vb=L, let g=gcd(u,v). Reject unless g divides L. One extended-gcd solution (a₀,b₀) gives all solutions

    a=a₀+(v/g)t,   b=b₀−(u/g)t,   t∈Z.

Positivity and any fixed linear marked comparisons give an integer interval I for t (possibly empty or unbounded). The genuine two-level condition a≠b removes at most one integer, so use at most two intervals. No other coupling remains within the assumed template.

## Wheel and exact first radius

Within a span, each label equals its fixed left landmark plus 2 times a prefix count of a,b. Thus every label is affine in t with integer coefficients. For any fixed wheel omission pattern of modulus W, enumerating t mod W classifies all admissible t; check unmodified labels separately. Testing a wheel class need not enumerate its numerical range.

The radius required by a candidate template is the maximum of the displacement over slots. Retaining the minimum and maximum original half-gap in each slot type reduces the radius function to at most four affine lines: for type a the two lines are a−min_original(a) and max_original(a)−a, and analogously for b. This maximum is convex and piecewise affine. On I∩(t₀+W Z), it suffices to test the available endpoints nearest every real crossing of two of those lines and the finite ends of I. To justify the unbounded case, each grid segment between crossings has an affine objective and reaches its minimum at the finite end unless constant; the objective is nonnegative, so no strictly decreasing ray without an end is possible. A wholly constant admissible grid needs any representative. Recover a,b and the common witness by substitution.

This gives magnitude-independent arithmetic complexity O(WN) per fixed wheel class, where N counts marked gap slots and tested fixed labels, apart from the Euclidean and number-size cost of exact arithmetic. There is no Cartesian product of spans. If each of s starting phases is unrestricted rather than given, enumeration of the at most 2^s assignments preserves correctness but not this bound. If overlap is allowed, every reused slot must agree in phase (or else it forces a=b). No primality claim follows from admissibility.

At 97→113 the a-start span contains 3 a slots and 2 b slots, hence 3a+2b=8. There is just one positive integer solution: (2,1). Splitting at 101 instead gives count equations a=2 and 2a+2b=6, of rank two; the same true tape is forced. Its wheel-sharp boundary remains 95 and 115 modulo 5.
