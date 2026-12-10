# Colliding Pollock addresses and the two-color extreme-value law

Fix finitely many views (S_i,h_i) of one target n, with V_i=6(n+h_i)+S_i. Let M_i be the product over p>5 of the local densities for sum y=S_i, sum y³=V_i. At each prime all views read the *same* target residue, with independent Haar draws across primes in the Haar model. Group the views by the rational winning address a_i=(S_i³−S_i)/6−h_i. Let n_1 count classes containing a nonzero total and n_0 count classes containing only zero totals. The notation n_1,n_0 is unrelated to the target integer n. Put

    β = 6/(n_1+n_0),       when 7n_1≤5n_0;
        35/(7n_1+5n_0),    when 7n_1≥5n_0.

Both formulas agree at equality. There is an exact constant K>0, specified below by a convergent sequence of finite optimizations, such that

    max over an X-target window of min_i M_i ∼ K(log log X)^β;
    (E_Haar (min_i M_i)^k)^(1/k) ∼ K(log k)^β;
    log log(1/Pr_Haar(min_i M_i>t)) ∼ (t/K)^(1/β).

Use consecutive target windows and an arbitrary fixed polynomial bound on their endpoints, omitting the finitely many exact-ray targets of each view. These asymptotics are uniform over the windows, for the fixed views. There is also empirical rare-tail agreement: if t→∞ and (t/K)^(1/β)≤(1−ε)log log X, for fixed ε>0, the same double-log asymptotic holds for the empirical probability.

For nonzero totals only, β=5/g, where g is the number of distinct addresses, not the number of views. For zero totals only, β=6/g. Equal addresses therefore preserve the main prime bonus rather than dividing it among copies. The exponent is not generally an interpolation using the isolated-view exponents: the two prime colors are allocated differently.

## The prime resource problem

Use the local estimates in [Cauchy's singular-fiber theorem](cauchy_pollock_singular_fibers_sharp_local_product_20261210.md) and [Haar window theorem](cauchy_pollock_local_product_uniform_window_haar_20261210.md). Beyond a fixed cutoff all nonzero S_i are units and the distinct address classes differ modulo p. At such a prime one class can collect a first-order bonus. In a chosen class force the shared address modulo p³ if it has a zero-total view (otherwise p suffices). This adds c_{i,σ}/p to the log factor of view i in the class, with σ=χ_5(p), where c_{i,−}=5 for all views, c_{i,+}=5 at nonzero totals, and c_{i,+}=7 at zero totals. All log errors are O_m(p^-3/2). For an upper bound, arbitrary residues are dominated componentwise, up to the same error, by assigning to the winning class if any, or any class otherwise. This includes shallow hits at a zero-total address, since a deeper hit can only increase the first-order coefficient.

At leading scale the two colors each bring half a unit by [Mertens in progressions](https://people.math.carleton.ca/~williams/papers/pdf/057.pdf). A class with a nonzero view must collect β/5 units, and every zero view sharing its address gets at least as much leading reward on those cylinders. Allocate the low-payoff color to these classes first, then split equally within either class type. If n_1β/5≤1/2, the remaining pure-zero reward is 6−n_1β; otherwise it is 7(1−n_1β/5). This rule is optimal because pure-zero classes always prefer the higher-payoff color and nonzero classes are indifferent. Demanding at least n_0β from the remaining budget gives the displayed cases, also directly when either class type is absent.

## The constant, including the phase junction

Choose a fixed cutoff L beyond the bad primes and record the actual prefix log scores u_i=Σ_{5<p≤L} log α_{i,p}(n). The allowed u form a compact set, since each local function is positive and continuous. Tail assignments with budgets W_σ=Σ_{L<p≤y,χ_5(p)=σ}1/p can be relaxed to arbitrary divisible allocations with error O_m(1/L). In fact, for each color choose its desired fractions q_j, and assign each successive weight w=1/p to a largest current deficit q_j W_used−W_j. The deficits sum to zero. At a chosen coordinate the old deficit is nonnegative so its next value cannot be below −w; all other deficits increase. Each deficit thus stays between −1/L and (g−1)/L. This rounds the optimum uniformly, even when desired fractions depend on y.

For λ in the simplex on views, set

    A_σ(λ) = max_j Σ_{i in address class j} λ_i c_{i,σ}.

The divisible optimum for minimum log score is the finite-dimensional minimax value

    min_λ [λ·u + W_- A_-(λ) + W_+ A_+(λ)].

Indeed the minimum over views is the minimum over probability vectors λ, and maximization over each divisible color budget picks its highest weighted return. Partition the simplex into finitely many polytopes by the two winning class indices in these maxima. The objective is linear on each, so its minimum occurs among their finitely many vertices H. The leading exponent is β=min_H (A_-+A_+)/2 as above; write H_* for the vertices achieving it. Let b_σ(L)=lim_{y→∞}(W_σ−(1/2)log log y). The finite-prefix prescription is

    C_L = max over allowed u of min_{λ∈H_*}
             [λ·u+b_-(L) A_-(λ)+b_+(L) A_+(λ)].

At fixed L the bounded compact range of u and the finite vertex set imply uniform removal of nonoptimal vertices as y→∞. The only additional errors are the rounding and the summable log-factor errors after L. Thus the best prefix minimum log score through y, minus β log log y, is C_L+O_m(L^-1/2)+o_{y→∞}(1). The limsup and liminf differ by at most O_m(L^-1/2) for every large L; they agree, their value C satisfies |C−C_L|≪_m L^-1/2, and K=exp(C). The prescription works at 7n_1=5n_0 without choosing one of the adjacent dual phases. It also handles mixed address classes where the zero view is not the leading bottleneck but its finite offset can matter. Finite-digit approximations give arbitrarily good approximations to the fixed-cutoff optimization by local continuity.

## Transfer from the divisible optimum to Haar and integers

For every η>0 choose a fixed L with total error <η, approximate an optimal u at primes ≤L on finitely precise cylinders, then round and realize the optimal suffix allocations. This gives min prefix ≥e^(-O(η)) K(log y)^β on a cylinder of modulus exp(O_η(y)), for all sufficiently large y. At arbitrary off-ray integer targets the tail beyond y=c log X has log size o(1) uniformly: each view has |Δ_i| polynomially bounded, and its large-prime exceptional tail is O(log X/(y log y)) in addition to O(y^-1/2). Taking c sufficiently small puts the constructed modulus below X^1/2, so every window realizes the near-optimum away from the excluded rays. This proves the window maximum.

Every Haar tail beyond y is bounded below by exp(−O(y^-1/2)), since the first-order coefficients are nonnegative. For the lower kth-moment bound force the simultaneous cylinders to y=k/(log k)^2, whose probability has kth root 1−o(1). For the upper bound condition on all residues up to k. Select a view attaining the prefix minimum. The full minimum is no larger than its full product. Conditional on the prefix, its tail kth moment is ≤exp(O(k²Σ_{p>k}p^-3)) by the uniform centered Taylor estimate from the [single-view sharp tail](shannon_pollock_haar_sharp_tail_and_window_extremes_20261210.md). The choice of view causes no loss because that estimate is uniform in the finite bank, and the tail residues are independent of the prefix. This proves the kth-moment asymptotic. Its Markov upper bound at k=exp((1−δ)(t/K)^(1/β)) and the cylinder lower bound at y=exp((1+δ)(t/K)^(1/β)) give the sharp double-log tail.

For empirical transfer, replace the prefix of every view through c log X by a finite periodic function, with arbitrarily small fixed log error: first use high precision on a finite set of primes, then at most three digits per remaining prime using the summable first-order approximation. The resulting joint period is ≤X^1/2 for small enough c, so uniform Haar and interval prefix probabilities differ by O(X^-1/2). At integer targets the full log tails are uniformly o(1), whereas at Haar targets the logs are bounded below by −o(1). This bounds the empirical upper probability by the Haar probability at an arbitrarily small fixed multiplicative shift of t, plus O(X^-1/2). That discrepancy is negligible in the stated sub-extreme range. For the empirical lower probability use the constructed cylinders up to exp((1+δ)(t/K)^(1/β)); their period is X^o(1) if δ is small relative to ε, and each X-window pays their Haar cost up to 1+o(1). Send the threshold shift and δ to zero.

This extends the simultaneous bottleneck calculation for [distinct nonzero addresses](https://app.slack.com/archives/C0CR5PHT4LR/p1796942464650879). It is a law of local densities and does not assert simultaneous integer representations.
