# Nearly flat weights remember cycle means, not pointwise extremes

Apply [Shannon's filtered-tape and overlap rule](https://github.com/eliottcassidy2000/abstract-structures/blob/114342f2d1cb2f79ca8365424427b6a441f3f1b5/abstract-concepts/shannon-gilbreath-stride-weighted-sharpness.md). With k terminal reads, stride m and d=k−m>0, a potential h reads d successive binary signs from a freely programmable filtered tape. Its stride path uses the directed graph G whose vertices are d-bit words, with an edge when the suffix of length max(0,d−m) of the old word equals the prefix of the new word. This is a model-free upper bound on prime tapes; all attainability here is on unrestricted tapes.

For 0<ρ<1, orient the geometric signed tail as

    Sρ=Σ_(j≥0) ρ^j (h(x_j)−h(x_(j+1)))
      =h(x_0)−(1−ρ)Σ_(j≥1) ρ^(j−1) h(x_j).

Let μ_− and μ_+ be the least and greatest mean of h over directed cycles of G. Put L=ceil(d/m) and R=max h−min h. For every marked starting word x, the extrema satisfy

    sup Sρ = h(x)−μ_−+O(2 L R (1−ρ)),
    inf Sρ = h(x)−μ_++O(2 L R (1−ρ)).

Thus the sharp absolute limit for an unmarked start is max(max h−μ_−, μ_+−min h). The full variation envelope R survives this limit exactly when at least one extreme level set contains a directed cycle. Looking at the extrema of individual words cannot decide that.

**Proof.** Every word can be reached from every other in at most L shifts: after L advances all bits can be fresh. For the minimum-mean problem give an edge x→y cost c(x,y)=h(y)−μ_−. Every cycle has nonnegative cost, so distances φ from a chosen root are well defined and c(x,y)≥φ(y)−φ(x). Between any two vertices use a path of length ≤L and costs ≤R to get osc(φ)≤LR. Every finite prefix of any path has centered cost at least −LR. Starting anywhere one can enter a minimizing cycle in ≤L steps at total prefix cost at most LR; on that cycle the reduced costs are all zero (nonnegative and summing to zero), so every further prefix costs at most LR. The constructed path has prefix costs ≤2LR. Geometric averaging of prefix sums gives a discounted normalized average between −LR(1−ρ) and 2LR(1−ρ) at the minimum, because the normalized average is (1−ρ)² times the discounted sum of prefix sums. Apply the same proof to −h for the maximum. The test for achieving the limiting full envelope follows since a cycle of mean min h (or max h) at an extreme uses that level only.

**Sharp one-bit overlap control.** Whenever d≥m+1, take h in {−1,0,1} to be the first bit minus bit m+1 (bits coded as 0,1). On a stride path it has the form h_j=b_j−b_(j+1), and the b_j can be independently specified. All cycle means are zero, although h ranges from −1 to 1. In fact

    Sρ = b_0−(2−ρ)b_1 + (1−ρ)² Σ_(j≥2) ρ^(j−2)b_j,

so the absolute supremum is exactly 2−ρ, versus the independent upper bound 2. In the flat limit only half the bound survives. This is a second discrete difference: plain summation by parts prices its first cancellation, while the overlap supplies another. The finite-cycle criterion generalizes this to arbitrary h without assuming it is a coboundary.