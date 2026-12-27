# Algebraic log-phase controllers cannot beat the fixed-ratio Collatz complexity fence

The [14-step gap-four controller](https://github.com/eliottcassidy2000/each-problem/commit/2b144be50b8834522e21c4e94a214716cfaa8025) has three allowed positive integer affine gates

    x -> r x + C_b/Q,  r=P/Q=19683/16384,
    P=3^9, Q=2^14, C_b=34159+288 b, b in {0,1,9},

each on its literal dyadic source residue. Its infinite positive itinerary, if any, must have factor complexity p(k)>=(ln Q/ln r)k−O(1), coefficient 52.8975569137... . A finite odd-modulus selector alone becomes eventually periodic and cannot produce such an ordinary positive orbit. The following extends this no-go to certain genuine irrational real-phase selectors without assuming the physical log orbit is an exact rotation.

## 1. General proportional-clock model and observer

Take a finite bank of integer gates x -> (3^{a_0 m_g} x+C_g)/2^{k_0 m_g}, where a_0,k_0>=1, r=3^{a_0}/2^{k_0}>1, m_g are positive integers in [m_min,m_max], C_g>=0, and every allowed gate is integral on its named source cylinder. There may be further legality restrictions, e.g. the paired ballot condition. Suppose a deterministic observer selects gate g using a finite state and the phase

    theta(x) = log_B(x) mod 1,

where B>1 is a fixed positive algebraic base. The union of all the phase partitions has b boundary points, each of the form log_B(beta_i) mod1 for positive algebraic beta_i. Each partition is a union of consistently half-open intervals (use the same orientation convention at every boundary). The finite-state update is determined by current state and phase cell, including the selected gate. Allow in addition any fixed odd modulus read of x: include the residue in the finite state, because all denominators are powers of two and the affine gate updates that residue deterministically. Let S be the resulting number of states.

**Theorem.** If the phase rotation alpha=log_B r is irrational, every infinite positive integral history consistent with this observer has

    p(k) <= S b m_max k + O(log(k+2)).

The implied constant depends on the fixed observer and initial condition. If alpha is rational, every such itinerary is eventually periodic. In the irrational case the necessary condition for an infinite positive ordinary history is therefore

    S b m_max >= (k_0 m_min ln 2)/(m_max ln r).

The result is only an obstruction for the named proportional-clock, finite-state, algebraic-cut log observers. It neither excludes nonproportional gates nor controllers with unbounded precision dyadic input reads.

## 2. Actual growth drifts by a one-sided exponentially small tail

Let m_j be the chosen gate lengths in units, q_j=sum_{i<j}m_i. Each positive integral gated history increases at least geometrically: x_j>=r^{m_min j} x_0. Writing c_g=C_g/2^{k_0 m_g}, its logarithmic increment is

    log_B x_(j+1)−log_B x_j = m_j alpha + eta_j,
    eta_j=log_B(1+c_g/(r^{m_j}x_j)) >= 0,
    eta_j=O(r^(−m_min j)).

The constant is uniform over the finite bank. Thus there is a real phase theta_* and a nonincreasing tail delta_j>=0 with delta_j=O(r^(−m_min j)) such that

    log_B x_j = theta_* + q_j alpha − delta_j.

No choice of future gates was dropped from delta_j: it is their full convergent correction sum. Its one-sided monotonicity is crucial for coincident shifted endpoints, not just its small absolute value.

If alpha is rational, the exact rigid phases belong to a finite periodic grid. For all sufficiently large j the correction is smaller than the nearest nonzero distance to any partition boundary. At a rigid phase equal to a boundary, the correction approaches from the same side (if it ever becomes zero, it stays zero afterwards). All eventual phase labels are determined by q_j modulo the fixed rotation denominator. Together with the finite controller this is a finite deterministic state graph, hence its gate sequence is eventually periodic. A repeated positive-growth affine block has unique perpetual 2-adic source −C/(3^a−2^k)<=0; its positive integral iterates cannot follow that block forever, also by strict real growth and the requisite ever-growing dyadic divisibility. Thus rational phase observers cannot realize an infinite positive integral gated history.

## 3. An algebraic separation lemma for the irrational rotation

For a master word of length N at unit clock increments, the critical phases are

    beta_i' − j alpha mod 1,  1<=i<=b, 0<=j<N,
    beta_i'=log_B beta_i.

Two DISTINCT critical phases have circular distance >=c (N+1)^(-D) for constants c,D>0 depending only on the fixed algebraic B,r,beta_i. This is the fixed-generator consequence of the [Matveev theorem on nonzero linear forms in logarithms](https://doi.org/10.1070/IM2000v064n06ABEH000314): multiply the phase difference by ln B, giving the nonzero form ln(beta_i/beta_l)−(j−j')ln r−m ln B, where integer coefficients are O(N+1). With finitely many fixed algebraic logarithms, the theorem gives log|form|>=−C log(N+1)−C'. Exact coincidences are deliberately retained as multiplicities, not assumed absent.

This is not a lower bound on the distance of the particular orbit's phase to a discontinuity; that phase could be transcendental or exactly on a critical point.

## 4. Coincident cuts and factor complexity

Fix a factor of k consecutive chosen gates beginning at late checkpoint j. Its unit-clock positions are increasing integers between 0 and N−1 with N=m_max k+1. Put theta=theta_*+q_j alpha modulo 1. Extend the corrections delta at its actual checkpoints to a nonincreasing sequence delta_l on the intervening master integer clock positions, choosing any monotone interpolation. Then the actual phase labels are selected from the master word of phase labels of

    theta + l alpha − delta_l,   0<=l<N.

For j>=C_1 log(k+2)+C_2 all corrections in this master word are shorter than half the minimum distance between distinct critical phases by section 3. So the forward arc of length delta_0 starting at theta−delta_0 and ending at theta can meet AT MOST ONE distinct critical phase class. If it meets none, the master word is an ordinary rotation word. If a class has multiplicity d, its d incidences correspond to d distinct master times (the original partition boundaries are distinct). The corrections delta_l are nonincreasing in that chronological order; therefore which incidences cross the class forms an initial segment of these d positions. Coherent half-open conventions count exact ties with one consistent side. There are at most d+1 possible crossing words; the two extremes are just the adjacent ordinary rotation cells. Thus at most d−1 additional intermediate words arise from that class.

If there are M distinct classes on the circle, the M ordinary open cells give at most M words. Adding all intermediate words gives

    # possible late master words <= M + sum_classes (d−1) = b N.

This argument includes exact coincidences, and also arbitrary initial theta. It is stronger than charging b choices per shifted boundary or treating each perturbation as an independent symbol error. With a specified starting finite state, the master word determines successive gate choices: read the phase label at l=0, choose gate, advance by m_g to the next read, and update the state. By induction the actual k-gate word is determined. Hence all late gate factors number at most S b N. The at most O(log(k+2)) earlier starting positions contribute only that many more. As N=m_max k+1 this proves the asserted complexity upper.

If endpoint labels use arbitrary isolated values rather than a coherent half-open convention, a slightly weaker bound (at most 2 b N) follows by allowing the d equality stages separately. The sharper b N statement is specifically for ordinary half-open interval observers. For nonalgebraic arbitrary endpoints, the separation bound above need not hold; no unrestricted result for their complexity is asserted.

## 5. Physical lower bound and consequence

The same fixed itinerary word of k gates, followed from two distinct checkpoints, has output difference equal to (odd numerator)/(2^(k_0 times total unit length)) times the input difference. As both outputs are integral, the input difference is divisible by 2^(k_0 m_min k). All checkpoint heights are distinct, and x_j<=R_max^j(x_0+C') with R_max=r^m_max and fixed C'=max c_g/(R_max−1). Every initial checkpoint up to

    j < (k_0 m_min ln 2)/(ln R_max) k − O(1)

has height below that difference modulus. Hence all those checkpoints have pairwise distinct next k gate words; the lower slope follows. Comparison with section 4 proves the stated obstruction.

For the three 14-step fixed-clock gates, S=1 and m_min=m_max=1, so the slope required is 14 ln2/ln(19683/16384)=52.8975569.... No finite algebraic-cut log_B partition with <=52 boundaries can produce a positive infinite itinerary. More generally S b<=52 is excluded when a finite control and arbitrary fixed odd-modular register are included. The variable proportional-clock form prices the extra unit positions explicitly rather than pretending every gate occupies the same length.

For example log_2 height has irrational alpha because powers of 3 and 2 are multiplicatively independent; any rational algebraic thresholds measured on the height-ratio circle meet the separation condition. The theorem applies even though the limiting real phase theta_* can depend on the entire hypothetical itinerary and need not be algebraic.

## Archive connections and limits

- [Literal integer normal form and factor complexity slope](https://github.com/eliottcassidy2000/each-problem/commit/2b144be50b8834522e21c4e94a214716cfaa8025): the physical forward cylinder is the source of the lower linear slope.
- [Renewable gap-four primitive atlas](https://github.com/eliottcassidy2000/math/commit/a4ba91ca2c603515e3414d9221d54463429c6c53): arbitrary finite gate scripts have positive realizations, but this is not an infinite selector theorem. Its full variable-clock bank is not proportional, so the present no-go cannot be applied wholesale to it.
- [Mahler fractional parts](https://github.com/eliottcassidy2000/math/commit/97c06cd1457a7d3d3796e456937e7b66a6c269a8): this new restriction works by complexity of literal phase reads, not by solving a general fractional-powers orbit problem.
- [Fixed-register ballot occupancy](https://github.com/eliottcassidy2000/math/commit/1fdfc0fb70466ed3105d238e414af7d1c3c9a91c): controller cost and orbit sparsity are distinct necessary metrics.

No general infinite ordinary Collatz orbit, unrestricted compiler or Gilbreath result follows.
