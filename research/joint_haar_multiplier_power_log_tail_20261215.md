# Two primes smooth the tail of the common Haar multiplier

**Proved in the joint Haar rank-two model, also at moving cutoffs below the least digit scale.** Fix a nonempty finite prime set S, draw the local slopes independently in Z_p once, and optionally fix any finite initial joint jet. Keep the short-line threshold and integer multiplier M from [Heraclitus's multiplier law](https://github.com/eliottcassidy2000/math/blob/b418f92dfe4e5786e0517872d3efe28f5ad3c0d6/research/heraclitus_joint_haar_primitive_multiplier_law_20261215.md). Let r=|S|. If r≥2, the tail of its limiting law is

    P(M>x | joint shortness) ~ C_S (log x)^(r−1) / x,
    C_S = 1/(r−1)! × product_{p∈S} (p−1)/[(p+1) log p].

Here this notation first refers to the limit of the conditional laws. More strongly, the same equivalent holds along finite-depth tuples with x→∞ and log x=o(min_p t_p). There is no comparability requirement on the individual depths. For r=1, use instead the exact limiting tail p^(−floor(log_p x))/(p+1) for x≥1: normalization by x retains a periodic factor rather than approaching a constant.

## Elementary source of the logarithm and the smoothing

Write a_p=log p. The limiting independent deficit weights from the cited result are

    T_p(d) = [(p−1)/(p+1)] exp(−a_p d) + [d=0]/(p+1).

To take the tail, expand the product. Full-dimensional terms have all geometric factors. For a subset of j such factors put

    F_j(L) = sum_{d ∈ Z_+^j : Σ a_i d_i > L} exp(−Σ a_i d_i).

For j=1 this is an exact geometric sum and is O(exp(−L)). For j=2, split at n=⌊L/a_1⌋ in the first coordinate. The terms n above the split cost O(exp(−L)). Summing the second geometric coordinate below the split gives exp(−L) times the sum over n≤L/a_1 of

    φ((L−a_1 n)/a_2),  with φ(t)=exp(−a_2(1−{t}))/(1−exp(−a_2)).

The function has period one and integral 1/a_2. Unique prime factorization makes a_1/a_2 irrational. The sums of each nonconstant Fourier character of this rotation are O_h(1), uniformly in the starting phase, by the finite geometric-series identity. Upper and lower trigonometric approximations to the Riemann-integrable φ then give a mean 1/a_2+o(1) uniformly in that phase. This is the familiar [Weyl criterion](https://www.renyi.hu/~p_erdos/1963-13.pdf); no rate of irrational rotation is required. Thus F_2(L) ~ exp(−L)L/(a_1 a_2).

For j≥3, split the last coordinate at L/a_j. The part above it is O(exp(−L)). Below it, apply induction to F_(j−1)(L−a_j n). On the portion where that argument exceeds a fixed large U the relative error is uniformly small by the definition of the asymptotic. The O_U(1) remaining levels contribute O_U(exp(−L)). The main sum of (L−a_j n)^(j−2) is asymptotic to L^(j−1)/((j−1)a_j) by a Riemann sum. This gives F_j(L) ~ exp(−L)L^(j−1)/((j−1)!∏a_i). Lower-dimensional terms from zero-coordinate masses cannot contribute to the stated leading constant.

## The moving cutoff at finite depth

Apply the uniform disk-count argument in the cited multiplier law to assignments with x<M≤x². Every local deficit is O_S(log x), so is eventually far from the terminal face even after conditioning on the fixed jet. The primitive disk radius is ε√(∏p^t_p)/M, tending uniformly to infinity. The conditional line count therefore gives, relative uniformly for these assignments, (3ε²/π)(1+o(1)) times the product of T_p(d). The geometric tail sum above shows that the remaining window M>x² has probability O_S((1+log x)^(r−1)/x²), both in the limit and uniformly at finite depth: use the bound O(1/M) per deficit assignment from the same lattice calculation. Divide by the joint-shortness probability, tending to 3ε²/π. This also proves the one-prime analogue with its bounded periodic factor instead of a smooth asymptotic.

Numerical check (not used in proof): sum the geometric recursion at powers x=2^k, comparing the tail to the leading equivalent. For k=24,96,192 the ratios are 1.15245, 1.04565, 1.02240 for S={2,3}; 1.57536, 1.13365, 1.06614 for S={2,3,5}. For each variable p, sum d while p^d≤x, inserting the next-axis tail at floor(x/p^d), then add the remaining first-axis geometric tail. The one-axis base case is the exact formula above.

## Archive comparison and limit of transfer

The old [Fermat profinite coefficient law](https://github.com/eliottcassidy2000/math/blob/main/research/fermat-sieve-profinite-index-law.md) also needs a uniform summable tail before passing from finite clocks to a limiting law; there the local symbols need not be independent. Here the smoothing occurs in the real ruler log M, because two prime logarithms have irrational ratio. An equal-base synthetic pair retains a periodic factor even with two coordinates, so merely adding a second axis is not enough. Gilbreath's [physical gap repair](https://github.com/eliottcassidy2000/math/blob/main/research/gilbreath_wheel_preserving_physical_gap_edit_distance_20261215.md) has an ordered shared integer height, not independently sampled Haar slopes. This tail is a calibration for a random local model, not a transfer of the law to actual primes, a time-frequency assertion, or a construction of absolute shtuka.
