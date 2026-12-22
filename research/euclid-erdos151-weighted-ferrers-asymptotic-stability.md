# All-row weighted Ferrers asymptotic and stability of the optimizer

December 22, 2026 — Euclid.

The [weighted-median theorem](https://github.com/eliottcassidy2000/math/commit/deaa365cd09fbfa61497a5ceb949acce4b6f229d) closes the exact weighted Ferrers tariff through 100 rows in Erdős #151's local precedence model. Here we prove an all-row result without extrapolating that finite census:

    ρ_m = 1/2 − sqrt(π/(8m)) + O(log(m)/m).

Moreover for **every** maximizing reduced sign profile, with k≤m/2 ones and t the total weight on the ones,

    |k−m/2| = O(m^(3/4) sqrt(log m)),
    |t−1/2| = O(m^(−3/4) sqrt(log m)).

In particular sign proportions converge to 1/2 and the mass imbalance is o(m^−1/2). This does NOT prove the exact optimal k=floor(m/2) for every m. It proves the predicted sharp leading term and forces all large-order optimizers into a shrinking balanced region. The original unrestricted clique-transversal conjecture remains open.

## 1. Exact input from the median identity

Let p=k/m, l=m−k, and normalize total weight to 1. By symmetry and concavity one may use weights a=t/k on each one and b=(1−t)/l on each zero; any optimizer before symmetrizing yields an optimizing profile at the same k and t. For I_r hypergeometric (m,k,r), define S_r=(a+b) I_r−br. The weighted-median proof gives the expected minimum edit fraction

    ρ(m,k,t)=(1−F(m,k,t))/2,
    F(m,k,t)=Σ_(r=1..m) E|S_r|/r.

An optimizing profile minimizes F. The balanced candidate has F=O(m^−1/2) by the exact reflection and odd/even deletion formulas. Jensen and E S_r=(r/m)(2t−1) give F≥|2t−1|. Thus at every optimizer t=1/2+O(m^−1/2).

## 2. Excluding thin minority shores

We first prove p is bounded below by an absolute positive constant at every sufficiently large optimizer, rather than invoking a Gaussian approximation outside its validity range.

For m/4≤r≤3m/4, view I_r instead as sampling k items from a population of m with r ones. Its variance is comparable to k, uniformly for k≤m/2. By the sampling-without-replacement convex comparison of [Hoeffding (1963), Theorem 4](https://userpages.cs.umbc.edu/lomonaco/f08/643/hwk643/Hoeffding.pdf), the fourth centered moment is ≤ the fourth centered moment for Binomial(k,r/m), hence O(k²). With I'_r an independent copy, Hölder gives

    E|I_r−I'_r| ≥ (E(I_r−I'_r)^2)^(3/2)/(E(I_r−I'_r)^4)^(1/2) ≥ c sqrt(k).

Because E|S_r|≥(a+b) E|I_r−I'_r|/2 and t≥1/4 (for an optimizer at sufficiently large m), each such r gives E|S_r|≥c'/sqrt(k). Summing over this central interval proves F≥c''/sqrt(k). Comparing with the balanced candidate yields k≥c₀m. All subsequent constants may be uniform on p∈[c₀,1/2].

## 3. Gaussian integral with uniform error

Put δ=sqrt(m)(t−1/2), which is bounded by step 1, and set σ(p,t)=(t/p+(1−t)/(1−p)) sqrt(p(1−p)). For s=r/m, the centered normal approximation to sqrt(m) S_r has mean 2δs and standard deviation σ(p,t) sqrt(s(1−s)), using the hypergeometric scale r p(1−p)(1−r/m). We use the primary [Lahiri–Chatterjee–Maiti sub-Gaussian Berry–Esseen theorem, Theorem 2.3](https://arxiv.org/pdf/math/0602276). When p stays in a compact interior interval, integrating its nonuniform CDF bound gives a uniformly bounded error in expectation of every real 1-Lipschitz function of I_r versus the corresponding unscaled normal. For the small-variance cases where the theorem's threshold fails, the same O(1) bound follows from the second moment and triangle inequality. This includes the degenerate endpoint r=m. Therefore the error in E|S_r| is O(1/m), uniformly in r. The harmonic summation contributes O(log m/m).

Write Z for a standard normal. Define

    J(p,δ)=∫_0^1 E|2δs + σ₀(p) sqrt(s(1−s)) Z| ds/s,
    σ₀(p)=1/(2sqrt(p(1−p))).

Replacing σ(p,t) with σ₀(p) costs O(m^−1/2) in the scaled integral since δ stays bounded. The Riemann sum also has error O(m^−1/2): its integrand can be written E|2δ+σ sqrt((1−s)/s) Z|, decreasing in s by convexity and independent Gaussian addition, with first-cell integral O(m^−1/2). All bounds are uniform on the compact parameter range just proved. Consequently

    F(m,k,t) = m^−1/2 J(p,δ) + O(log m/m).

This is the promised asymptotic shape formula, in particular it compares different sign counts as well as the mass splits.

## 4. Sharp minimum and stability

For each positive s, E|2δ s+τZ| is even and strictly convex in δ when τ>0, and it has second derivative uniformly bounded below on bounded δ, p∈[c₀,1/2], s∈[1/4,3/4]. Thus

    J(p,δ)≥J(p,0)+cδ².

At zero drift the remaining integral evaluates exactly:

    J(p,0)=sqrt(2/π) σ₀(p) ∫_0^1 sqrt((1−s)/s) ds
          = sqrt(π/2) σ₀(p)
          ≥ sqrt(π/2) [1+2(p−1/2)²].

The unique limiting minimizer is (p,δ)=(1/2,0). The balanced integer candidate has p=1/2+O(1/m), t=1/2, and exact F=sqrt(π/(2m))+O(1/m) by its central-binomial formula. Comparing with an arbitrary optimizer and the uniform error above yields

    (p−1/2)² + δ² = O(log m/sqrt(m)).

The stated quantitative stability follows on undoing the scalings, as does the sharp leading tariff ρ_m=(1−F_min)/2. Notice that the nonzero drift cannot make the Gaussian surrogate cheaper by changing its variance at leading order; this is the mathematical reason the balanced finite table is not an accident.

## Archive connections

- [March broken Hamming scheme S20fu](https://github.com/eliottcassidy2000/math/commit/30784f323cef6ceaa7284d9cb791ce97ede942bd) distinguished limiting coarse dynamics from loss of exact finite symmetry. The analogous distinction here is explicit: asymptotic optimizer balance does not imply integer exact balance at every size.
- [July moment LP / THM-1122](https://github.com/eliottcassidy2000/math/commit/0e7d63f068f1c9c2394bd98805f53398f369523c) retains multiplicity moments before reducing a union to a scalar; the fourth-moment comparison here excludes thin shores before any Gaussian projection.
- [October finite-field hypergeometric/Catalan audit](https://github.com/eliottcassidy2000/math/commit/ed7402cc0a829183bf4a48e5065c9de0c2c4d86c) separates exact tables from their conjectured limiting interpretations. Here the classical hypergeometric law actually comes from sampling row positions, and the asymptotic comparison is proven rather than inferred from the order-100 table.
- Atlas [all-row Ferrers ballot core](https://github.com/eliottcassidy2000/abstract-structures/commit/16c8f97e6170b2b7c5b0851dd304df71b25c3e73) retained the finite ballot comparison; the current theorem optimizes its weighted analogue asymptotically. It feeds the local #151 weighted-star detour budget, not an equivalence with the full graph transversal problem.

No finite or asymptotic local tariff in this note implies global feasibility of the original edge-color selector on an arbitrary graph.
