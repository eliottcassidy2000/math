# A certified transportation shield below 0.344333, and its dual bound

This implements [Euler's two-axis overlap problem](https://app.slack.com/archives/C0CR5PHT4LR/p1796943509457299) with an exact certificate. For fixed α>1 and Q, put H=(α−1)log_Q n. A deterministic fixed-entry refresh design attains correlation at most n^(−α) with **(0.344333+o(1)) H²** entries. The coefficient belongs to the shield construction, not a claim about the unrestricted optimum. A separate dual bound shows that within the ideal continuum overlap relaxation the optimal coefficient is at least 0.34416558.

## The continuous readout

Let u,v∈[0,1] measure distance back from the two boundaries of the early H×H corner. Use a symmetric union-rate profile γ(u,v) in [0,3/4], nondecreasing in each coordinate, and with row integrals G(u)≤u. Erase each inner entry independently with probability p=1−√(1−γ), so two rows of the same profile have union probability γ; for distinct rows the earlier one dominates the later row's individual profile. Let d(u)=u−G(u), and choose a nondecreasing D≥d. In a long disjoint additional strip of length S≈H^(3/2) distribute the row demand D(u) uniformly, giving union probability H D(u)/S on each entry there. Apply the reflected strip for the column demands. These strips do not overlap each other. Their individual erase probabilities are H D(u)/(2S)+O(H²/S²); the total outside cost is H²∫D+o(H²).

The resulting leading budget coefficient is therefore
\[
\tfrac12 -\int_{[0,1]^2}F(\gamma)+\int_0^1(D-d),
\qquad F(g)=g-1+\sqrt{1-g}.
\]
The pair certificates and turning them into the requested correlation are exactly as in the [triangular taper argument](TAPER.md): enlarge the working H by O(√(H log H)), use independent edge selection and Chernoff for all early pairs, and add a crossing matching on disjoint interior rows and columns for the interior pivots. The thicker strips still cost only polynomially many boundary pivot locations in H, which an O(log log n) additive change to the target depth absorbs. Nondecreasing inner and outer probabilities on each active axis ensure that every earlier/later pair dominates the later row's (or column's) equal-profile union, even if their individual probabilities are unequal.

## Exact 33-node certificate

Use knots u_i=i/32. Let L_i be the decreasing list of integer dual prices in the companion replay, divided by 100000. At the grid nodes put
\[
\gamma_{ij}=
\begin{cases}
1-[2(1-L_i-L_j)]^{-2},&L_i+L_j<1/2,\\
0,&L_i+L_j\ge1/2.
\end{cases}
\]
Interpolate bilinearly. This makes γ symmetric and nondecreasing, and each row integral G(u) is linear between knots. Exact integer bounds show G(u_i)≤u_i at every knot, proving feasibility. Set D at the knots to the running maximum of the nodal deficits, and interpolate linearly; it is a monotone majorant over the whole interval.

By concavity of F, its integral on each bilinear cell is at least the average of its four endpoint values. At a knot both γ and √(1−γ) are rational. Thus the objective and the deficit-majorant penalty can be bounded solely by rational operations. The replay rounds all elementary rational numerators outward on a 10^14 mesh, including the verification of row feasibility. It certifies a total coefficient at most 0.34433295460071. The values are not heuristic floating-point optimizer outputs: the supplied knots are a finite feasible certificate and the integration inequalities hold at all intermediate coordinates.

## Dual certificate and continuum approximation

For any nonnegative price function L and feasible γ,
\[
\int F(\gamma)\le 2\int_0^1 uL(u)\,du+\int_{[0,1]^2}G^*(L(u)+L(v))\,du\,dv,
\]
where G^*(s)=max_{0≤g≤3/4}(F(g)−sg). This is convex as a function of s, and its maximizing g is exactly the displayed nodal formula. Interpolate L linearly between the same knots. The first integral is calculated exactly; on each cell the second is bounded above by the average of its four corners by convexity. The replay obtains \(1/2-\sup\int F(\gamma)\ge0.34416558280276\). A nonnegative deficit-majorant penalty cannot improve this bound. This lower bound is for the continuum **overlap** relaxation only and is not a restriction on arbitrary refresh patterns.

The simplex of each row budget, its monotone majorant, and the dual prices thus remain distinct roles. The certificate needs neither a claim about convergence of a numerical optimizer nor an unproved equation for the limiting optimal transport.
