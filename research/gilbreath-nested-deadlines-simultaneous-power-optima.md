# One nested deadline bank simultaneously optimizes every integer power

The [sharp cubic lower bound](https://github.com/eliottcassidy2000/math/blob/467d0590436db6c892ab01cc61e71750af3b9940/research/gilbreath-nested-deadlines-sharp-universal-competitive-ratio.md) and [vanishing-bias attainment](https://github.com/eliottcassidy2000/math/blob/980cd700235dfb8c8df4824faa200d7b17848370/research/riemann-gilbreath-optimal-nested-deadlines-attainment.md) extend to all integer powers with the *same* insertion order. This distinguishes genuinely all-budget performance from optimizing one chosen Taylor coefficient of the capacity.

Normalize log-span length to one. If l_i are the gaps when an irrevocable, single-cut strategy has n gaps, then for each integer r≥2 its limsup of n^(r−1) Σ_i l_i^r is at least

    C_r = (1−2^(1−r))/((r−1)(log 2)^r).

For the longest-gap strategy splitting at depth j with fractions 1/2 ± 1/(8 sqrt(j)), the ordinary limit is exactly C_r for every r≥2 simultaneously.

## Entropy lower bound for every integer power

Put A_n=Σ l_i^r and H_n=−Σ l_i log l_i. A split of one gap of length l into fractions p,q=1−p removes l^r (1−p^r−q^r) from A_n and adds l h(p) to H_n, where h is binary Shannon entropy in nats. The finite geometric identity

    1−p^r−q^r = pq Σ_(v=0)^(r−2) (p^v+q^v)

has every summand minimized at p=q=1/2, by convexity for v≥1 and constancy for v=0. Hence 1−p^r−q^r ≥ 4pq (1−2^(1−r)). The binary entropy bound h(p)≤2 sqrt(pq) log 2 from the cubic proof and (4pq)^(r/2)≤4pq then give

    A_n−A_(n+1) ≥ [(1−2^(1−r))/(log 2)^r] (H_(n+1)−H_n)^r.

Assume C=limsup n^(r−1) A_n finite. Jensen in the length-biased law gives H_n≥−log(A_n)/(r−1), while H_n≤log n, so H_n=log n+O(1). Hölder gives Σ_(n≤N) n^(r−1)(ΔH_n)^r≥(Σ ΔH_n)^r/(Σ 1/n)^(r−1)=log N+O(1). By summation by parts,

    Σ_(n≤N) n^(r−1)(A_n−A_(n+1))
      ≤ (r−1)(C+ε) log N + O_(r,ε)(1)

for any ε>0. Indeed n^(r−1)−(n−1)^(r−1)=(r−1)n^(r−2)+O_r(n^(r−3)), the final boundary term is nonpositive, and A_n≤(C+ε)n^(1−r) eventually. Comparing and sending ε to zero gives the stated lower bound.

## Simultaneous attainment

Use the uniform overshoot theorem for the above strategy from the linked attainment proof. With h=log 2, the size-biased leaf at threshold t has length exp(−t−U_t) and U_t converges to uniform on [0,h], with uniformly bounded support. Thus

    n(t)e^(−t) → E exp(U) = 1/h,
    A_(n(t)) e^((r−1)t) → E exp(−(r−1)U)
                        = (1−2^(1−r))/((r−1)h).

Multiply the second limit by the (r−1)-st power of the first. As in the cubic proof, a partial tied batch changes only o(e^t) leaves of length e^(−t) and hence changes the power sum by o(e^((1−r)t)). This proves the ordinary limit at every budget for every fixed r. The tree is unchanged across the countably many r.

Equivalently, if a gap is sampled with probability proportional to its length, the normalized length n·l converges in distribution to exp(−U)/h, a log-uniform variable on [1/(2h),1/h]. Its maximum also converges to 1/h: at each intermediate stage the maximum is e^(−t), and the count asymptotic already proved gives n e^(−t)→1/h. The constant 1/h is the sharp universal limsup for n max_i l_i, since n^(r−1) Σ l_i^r ≤ (n max l_i)^(r−1) and C_r^(1/(r−1))→1/h.

For example the exact constants are 1/(2(log 2)^2) for squared gaps, 3/(8(log 2)^3) for cubic gaps, and 7/(24(log 2)^4) for fourth powers. The arithmetic mechanism is entropy paid by a local split, and the same phase mixing supplies all of the matching moments. These are gap statistics of the abstract nested menu, not estimates for prime gaps.
