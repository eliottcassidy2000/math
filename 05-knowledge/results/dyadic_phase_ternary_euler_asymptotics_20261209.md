# Ternary hard-core addresses: a dyadic phase and a square/cube Euler count

This extends the [Jacobsthal conflict-path and plateau compiler](session313_zeckendorf_target_selection_20261113/FIBONACCI_CONFLICT.md), the [curried Zeckendorf seam](curried_euler_zeckendorf_seam_20261209.md), and the [two–three survey by mechanism](two_three_closure_golden_pentagon_20261206/SURVEY.md). The symbolic code here is not claimed to be the full cycle-conflict graph of a tournament.

## A canonical section of the Jacobsthal plateaus

Index code sites from i=0 at the low end. Use digits 0,A,B, never two adjacent active sites, and order words by their high sites with 0<A<B. With J_t=(2^t−(−1)^t)/3, symbolic rank e gives local weights J_(i+2) for A and 2^(i+1) for B: these are the two branch offsets from the Jacobsthal count. Keep χ=sum over A sites of (−1)^i. Thus u=(3e+χ)/2 gives A local weight 2^(i+1) and B local weight 3·2^i. A shift preserves exactly the proposed rule (e,χ)→(2e+χ,−χ), since A weights obey J_(j+1)=2J_j+(−1)^j. The eigenvalues are 2 and −1, not 2 and 3.

Think of A as the binary tile 10, B as 11, placed at bits i+1,i; a free zero is a monomer. Activity spacing prevents overlapping tiles. To invert, scan high to low, consume a free 0 as a monomer and a 1 with its following bit as a tile. The only obstruction is an unmatched last 1: the terminal run of 1s must have even length. Its length is v_2(u+1). Thus the image E is exactly the given valuation-parity set. The map preserves order: at the highest differing site, each earlier branch lies strictly below the next branch, from the binary weights and the blocked neighbor. Consequently e counts the elements of E strictly below u. In the older bypass W(u) with increments W(u+1)−W(u)=1_E(u), the new map chooses the **last index in each plateau of W**, not an arbitrary representative.

With f=1_E, one has f(2u)=1 and f(2u+1)=1−f(u). The density is 2/3 by the disjoint residue classes v_2(u+1)=0,2,4,... . On any interval of length H the discrepancy is O(log(2+H)) uniformly in its location: each modulus below scale H contributes at most one of rounding error, and all remaining classes sit inside one progression of spacing >H. Even with its three symbolic letters, E is not 3-automatic. For an alleged eventual period T, take u arbitrarily large with v_2(u+1)>v_2(T) of opposite parity to v_2(T); then u+T+1 has valuation v_2(T). Since the 2-automatic set is not ultimately periodic, [Cobham's theorem](https://arxiv.org/abs/2304.09223) rules out a base-3 automaton. This is a precise transfer to the archive's base-rigidity question, rather than another example of merely seeing the numeral 3.

## The Euler product and the signed secondary term

More generally fix h≥2, put m=2^h−1, and allow exponents E_h={u≥0: v_2(u+1)≡0 mod h}. With P_h(x)=sum_(u in E_h)x^u, the even and odd branches give

    P_h(x)=1/(1−x²)+x^m P_h(x^(m+1)).
    (1−x²)P_h(x)=1+x^m−x^(m+2)+O_h(x^(3m+2)).

The odd branch is u+1 divisible by 2^h with the same phase after removing that power. The local coefficients first differ from the square-only law by +x^m and then the correction from its overlap by −x^(m+2). Hence for the admissible integers with these exponents at each prime,

    D_h(s)=∏_p P_h(p^(−s))
          = ζ(2s) ζ(ms) / [ζ((m+2)s) ζ(2ms)] · R_h(s),

where R_h has an absolutely convergent Euler product for Re(s)>1/(2m+2). For the expansion, multiply (1−x²)P_h(x) by (1−x^m)/[(1−x^(m+2))(1−x^(2m))]; the first nonconstant residual term is +x^(2m+2). It is also convenient to write D_h(s)=ζ(2s)ζ(ms)B_h(s), where B_h converges absolutely for Re(s)>1/(m+2). All those real local factors are positive at the two main poles.

If N_h(X) counts admissible integers up to X, then

    N_h(X) = C_2(h) X^(1/2) + C_m(h) X^(1/m)
             + O_h(X^(1/(m+2)) log(2X)),
    C_2(h)=ζ(m/2) B_h(1/2)>0,
    C_m(h)=ζ(2/m) B_h(1/m)<0.

For h=2 this proves the square–cube claim with a **negative** cube-root correction and an elementary O(X^(1/5) log(2X)) error. The first local cyclotomic scales are +2,+3,−5,−6; the residual starts at 8. The negative main correction is due to ζ(2/3)<0, not to a negative density of cube events. The local exponent restriction is multiplicative over coprime integers, not a submonoid under all multiplication: at h=2 the exponents 2 and 3 are legal but 5 is not.

### Counting proof, without a Tauberian remainder assumption

Let V_m(Y) count ordered pairs A,B≥1 with A²B^m≤Y. The hyperbola cut at T=Y^(1/(m+2)) counts B≤T and A≤T and subtracts their rectangular intersection. Summing the two floor terms by the integral estimates for sums of j^(−m/2) and j^(−2/m) cancels the rectangular main terms, giving

    V_m(Y)=ζ(m/2)Y^(1/2)+ζ(2/m)Y^(1/m)+O_m(Y^(1/(m+2))).

Write B_h(s)=K_h(s)/ζ((m+2)s), with K_h absolutely convergent for Re(s)>1/(2m). First convolve V_m with the coefficients of K_h: absolute convergence at θ=1/(m+2) preserves the O(Y^θ) error and permits extending each main sum to infinity with the same error bound. Now convolve with μ(d) supported at d^(m+2). The error sums to O(Y^θ sum_(d≤Y^θ)1/d); the two truncated main terms can again be completed with O(Y^θ) tails by elementary estimates. This yields the stated two constants and error. The sign uses the usual alternating-series continuation of ζ on the real interval (0,1).

### A literal curried square/odd-power factor

Every admissible n is uniquely n=A²B^m with B squarefree. Give the right-hand function B; at each p dividing B the exponent of A must be (m+1)/2 times a value in E_h. At each p not dividing B it is unrestricted. In particular the main constant has another positive expression,

    C_2(h)=sum_(B squarefree) B^(−m/2)
             ∏_(p|B) [(1−1/p) P_h(p^(-(m+1)/2))].

This follows directly from the identity for (1−x²)P_h(x) at x=p^(−1/2). It is an exact local interface: the square part is not freely independent of the odd-power part. It is the same distinction as in the earlier Zeckendorf seam, but a different construction.

## Which 2–3 questions this moves

- **Ternary language versus arithmetic base:** the Jacobsthal recurrence comes from three branches with lengths 1,2,2. The spectrum 2,−1 and Cobham's obstruction prevent treating these as unrestricted base-3 places. This is the clean answer to the rigidity question in the [60-style mechanism survey](two_three_closure_golden_pentagon_20261206/SURVEY.md), not a result about missing ordinary ternary digits in powers of 2.
- **Collatz phase versus clock:** in the coordinate u+1, the two affine moves 2u+1 and 3u+2 multiply by 2 and 3. The first toggles the parity phase; the second preserves it. They commute and do not implement Collatz's branch or stopping mechanism. The earlier [2–3 wheels](two_three_wheels_synthesis_20261116/README.md) retain multiplicative order; this phase sees only the 2-adic valuation and discards that order data.
- **Euler scale versus symbolic arity:** for parity h=2, 3 is the first permitted odd valuation, hence it gives actual X^(1/3) support. Keeping the alphabet unchanged as inspiration but changing the valuation filter to h=3 replaces that secondary exponent by 1/7. That isolates why 3 occurs here rather than attaching it to every ternary-looking object.
- **Chan–Pak and square-sum:** the known full odd-cycle conflict path cannot realize the unbounded typed language; see the cited conflict-path theorem. The physical selector would need an independently verified marked interface that controls extra cycles. Square and cube powers in this Euler product are multiplicative counting scales, not sums of square-adjacent vertices or a Pollock decomposition.

Exact verification can enumerate the code and the valuation set on binary intervals; it can separately compute local Taylor coefficients using the membership predicate. The expressions above are symbolic proofs and do not rely on finite fitting.
