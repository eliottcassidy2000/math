# Almost every maximal tower in the upper dyadic band starts binary

Take a uniform **unlabeled arity multiset** conditional on height h and total L, with L/2^h→λ for a fixed 3/2<λ<2. Write N₂ and N₃ for the binary-start and ternary-start counts from [the exact dyadic-band census](https://github.com/eliottcassidy2000/math/blob/e15fb9173ac8de3ac82a03d46f7ab2436fd574a7/research/hardy-marked-tower-one-tag-height-gaps-and-census.md). Both counts grow, but the ternary family is exponentially smaller on the partition scale:

    log(N₃/N₂) = −C[(λ−1)^γ − (λ−3/2)^γ] 2^(γh) + o(2^(γh)),
    γ = ρ/(ρ+1),  ζ(ρ)=2,
    C = (ρ+1) [Γ(ρ) ζ(ρ+1)/(−ζ′(ρ) ρ^ρ)]^(1/(ρ+1)).

Numerically ρ≈1.72864 and γ≈0.63352. This answers the nested-bank sampling question, which is different from picking a uniform integer partition of leaf counts or a labeled set partition.

## The padding partition scale

The number g(j) of ordered arity lists of weight j is the classical ordered-factorization count, because arity weights multiply, although the padding weights add. Use [Hwang's ordered-factorization asymptotic](https://www.sciencedirect.com/science/article/pii/S0022314X99924678), Σ_(j≤x)g(j)∼−x^ρ/[ρ ζ′(ρ)]. Removing the empty type and at most one type at the geometrically spaced spine weights does not change that summatory main term. Either family has a padding product P(z)=∏_(j≥2)(1−z^j)^(-b_j), with this same weighted-part inventory b_j.

By partial summation, Σ b_j e^(−u j) ∼ A u^(−ρ), A=Γ(ρ)/(−ζ′(ρ)). Sum over the geometric occupation number in log P:

    log P(e^(−t)) = Σ_(l≥1) (1/l) Σ_j b_j e^(−tj l)
                  ∼ K t^(−ρ),   K=A ζ(ρ+1).

Dominated convergence uses Σ b_j e^(−u j)=O(u^(−ρ)) for all u>0, with the large-u case supplied by exponential decay. The same partial summation with one or two additional j factors gives first and second t-derivative asymptotics −ρK t^(−ρ−1) and ρ(ρ+1)K t^(−ρ−2), respectively.

For completeness the leading logarithm of an **exact** coefficient p(n)=[z^n]P, not just a cumulative count, is C n^γ. The upper bound minimizes log P(e^(−t))+tn. For the lower bound use the independent geometric occupation model at a tilt where the mean is asymptotic to (1−ε)n. Its variance is o(n²), so a window [(1−2ε)n,(1−ε/2)n] has probability tending to one. Undoing the tilt gives a lower bound for the sum of coefficients in this window with logarithmic rate tending to C n^γ as ε→0. Pick the largest coefficient there (the loss is at most log(n+1)). Every sufficiently large difference from its index to n is a nonnegative combination of 5 and 7, both weight types permitted in either padding class. Appending a fixed corresponding multiset gives an injection into the exact coefficient at n. This proves the matching lower rate.

Finally substitute the two available padding budgets, L−2^h and L−3·2^(h−1). Both diverge and are asymptotic to fixed positive multiples of 2^h. Subtract their coefficient logarithms. The conclusion compares two explicitly defined finite group-construction families; no statement is made about unrelated automorphism towers.
