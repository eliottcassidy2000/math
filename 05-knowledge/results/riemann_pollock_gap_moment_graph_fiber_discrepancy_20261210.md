# A graph-fiber count sharpens the Pollock gap-moment remainder

The [stationary gap-moment formula](pollock_local_deficit_stationary_gap_moment_20261210.md) counts real-plus-local feasible targets in fixed balanced-index-total Pollock shells. Its leading constant is unchanged. The remainder can be sharpened from (O(R^{5/2-1/72})) to

    O_G(R^(3/2) (1+log R)^9),    R asymp M^(2/3), G=1368.   (1)

Thus in the full initial window the error is only (O_G(M(1+log M)^9)), versus a deficit of order (M^{5/3}). This still counts same-shell real-plus-all-prime feasibility, **not** integer representations.

The two ingredients are more precise than bracketing on a common CRT grid. On the odd primes we keep disjoint weighted descent cells with their own moduli. At 2 the singular chart is a **graph in the A coordinate once B is specified**. Even after intersecting several translated tests, that graph property lets us count by B-slices. A cubic divided-difference identity limits the number of deep dyadic labels and keeps the logarithmic power independent of the number of overlapping shells.

## The slice-counting rule

Let (mathcal D) be any of the real one-shell or two-endpoint overlap domains in the preceding gap theorem (using the scaled coordinate range (1le All R)). A horizontal slice at B is an interval, of length (ell(B)). The B support has length (O_G(R^{3/2})), and the total variation of the extended length function is (O_G(R)), counting its jumps at the support ends. For example the endpoint conditions contribute the lower bounds (Age(sqrt{10}|B|)^{2/3}) and (Age(sqrt{10}|B-dM|)^{2/3}-d), with (dle G). A target-range cutoff contributes the linear bounds (-B/Mle Ale R-B/M). Each lower-bound function is monotone on at most two pieces and can first be clipped to the (O(R)) A-range. Finite maxima, minima, and positive part preserve the stated variation bound.

Suppose an odd-prime branch choice leaves one A residue modulo (Q_{A,o}) and one B residue modulo (Q_{B,o}); suppose the dyadic choice permits some B residues modulo (Q_{B,2}) and, at each such residue, at most one A residue modulo (Q_{A,2}). Put (Q_A=Q_{A,o}Q_{A,2}), (Q_B=Q_{B,o}Q_{B,2}). Then the number of integer points on that branch equals its Haar density times the real area, with error

    O_G(R^(3/2) + R Q_(B,2)/Q_A).                            (2)

Indeed for each actual B with a permitted residue, the number of A's on its one progression is (ell(B)/Q_A+O(1)). There are only (O_G(R^{3/2})) integers B in range, **regardless of how large the combined CRT modulus is**. For the weighted main term, the discrepancy of summing (ell) over one B progression against its integral divided by (Q_B) is (O_G(R)) by bounded variation. There are at most (Q_{B,2}) permitted B residues modulo (Q_B) since the odd part fixes one. Sum and divide by (Q_A). In particular there is no (Q_A Q_B) boundary bill.

## Local cells for all labelled tests together

A labelled test at offset (jin[0,G]) uses (A_j=A+j, B_j=B-jM). It suffices to count intersections of **positive** membership tests: a prescribed series of misses between two successes is a finite inclusion–exclusion of such intersections, with constants depending only on (G).

For each of the recursive odd primes (3,7,19,23,47), the local classification splits acceptance according to its first primitive weighted depth (h). At that depth the test specifies one of a bounded number of residue pairs after dividing by ((p^{2h},p^{3h})), with primitive modulus at most (p^2). The nonrecursive odd primes have only the finite primitive test. Drop depth past (h_{max}) chosen so that (p^{2h_{max}}>C R), where (A_jle CR) uniformly. Such depths cannot occur in the count because (A_j) is a positive integer. Their omitted profinite mass per label is (O_G(R^{-5/2})). For a choice of compatible local cells at one odd prime the intersection is still a single residue per coordinate, using the largest exponent in each coordinate. CRT over the odd primes gives the hypothesis of (2).

At 2 take the [exact dyadic normal form](pollock_joint_moment_dyadic_complete_20261210.md). After (h) all-even descents, each regular or fixed singular chart can be subdivided into finitely many primitive residue pairs, with exponents shifted by (2h) and (3h). On the remaining singular chart use the explicit invariant

    J = (W³−5H²)/4,  W=(A_j/2^(2h))/2,  H=(B_j/2^(3h))/2.

Here W and H are odd. A finite decision at valuation depth (v) fixes (Jmod 2^v) (each admissible reduced residue can be taken separately). Once (Hmod 2^{v+2}) is fixed, the congruence (W^3equiv5H^2+4Jmod 2^{v+2}) fixes (Wmod 2^{v+2}) uniquely: cubing permutes odd residues modulo every power of 2. Thus a cell at these depths is one graph, with exponents (2h+v+3) for A and (3h+v+3) for B. Extra fixed precision for the primitive chart can be included in both with a bounded adjustment. In an intersection, take a constraint attaining the largest A modulus; it fixes at most one A residue once a class modulo the largest B modulus is known. The other constraints only remove some classes. Also

    Q_(B,2) / Q_(A,2) ≤ O(2^(max h)) ≤ O_G(√R),

because each single local chart has B exponent at most its A exponent plus (h+O(1)), and the largest A exponent is not smaller than that of the chart furnishing the largest B exponent. This is exactly the ratio required to make (2) (O_G(R^{3/2})) per branch assignment.

## The deep tests are sparse and the boundary errors are small

As at odd primes, an all-even depth with (2^{2h}>CR) cannot occur at a counted positive label; its Haar tail is (O_G(R^{-5/2})). Truncate the decision about J at (v=t=lceillog_2 Rceil+O(1)). The uncertain cell (Jequiv0mod2^t) is itself a graph. At depth h, only (O_G(R^{3/2}/2^{3h}+1)) integers B even qualify, and for each of them there are (O_G(R/2^{2h+t}+1)) integers A. Summing this product over h gives (O_G(R^{3/2})). Its Haar mass is (O_G(2^{-t})) by the same unique cubing condition times the geometric descent masses (2^{-5h}), giving another (O_G(R^{3/2})) in the area term. Translating the tests preserves the Haar bounds, and the physical uncertainty estimate holds on every overlap domain. Consequently even complement tests can safely be handled by replacing the local indicators first and then using inclusion–exclusion.

To count branch assignments, set a fixed high-depth threshold depending only on G. At any recursive odd prime, two different labels cannot both have high h, since their A difference is a nonzero integer of size at most G. Hence the total odd-prime branch count is (O_G((1+log R)^5)). At 2 there is also at most one high all-even depth. Moreover a high valuation of J at label (j) implies high divisibility of the single polynomial

    F(j) = (A+j)^3 − 10(B−jM)^2,

because (F(j)=2^{6h+5} J) in the associated singular chart. **At most three distinct labels** can have (v_2(F(j))>3lfloorlog_2(G+1)floor). Otherwise evaluate the leading coefficient 1 of the monic cubic by Lagrange interpolation on four such labels. Every denominator is a product of three nonzero label differences with total valuation at most (3lfloorlog_2(G+1)floor); all four terms would be even, a contradiction. Thus only three singular J depths can vary beyond the fixed threshold. Together with the one possible varying all-even depth this costs at most (O_G((1+log R)^4)) dyadic assignments. Impossible intersections need not be counted. This argument applies equally to translated (2)-adic moment pairs, not just to integer replays.

Combine with (2). Every fixed labelled pattern differs from its Haar probability times real area by (O_G(R^{3/2}(1+log R)^9)). The noncritical geometric terms in the [original gap-moment calculation](pollock_local_deficit_stationary_gap_moment_20261210.md) already cost (O_G(R^{3/2}+M)): approximate an endpoint-overlap length at fixed separation by ((2w(A)-dM)_+), and trim finitely many labels at the top. Replacing its local counting step by this estimate proves (1) throughout its regime. In particular in the saturated range,

    MR−C(M,R)
      = (3/5)(√10/2)^(2/3) M^(5/3) Σ_(d≤G) d^(5/3) κ_d(M)
        + O_G(M(1+log M)^9).

The graph property, rather than probabilistic independence of neighboring labels, is what pays the smaller error. A finite arithmetic check tested 35,944 odd cubing and singular-residue cases through modulus 2^15; the proof uses invertibility, not that finite check. Compare the earlier [marked-circuit separation](riemann_pollock_rare_quarter_moore_circuits_and_three_way_calibration_20261210.md): there too one conditional coordinate retains information the marginal sieve discards, but its Kummer calculation is independent of this polynomial graph.
