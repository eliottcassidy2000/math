# Rule 118's clock at fixed density: uniform in the bulk, Poisson at the dilute edge

[The primitive-necklace winding result](https://github.com/eliottcassidy2000/math/blob/5612cbae81fc916869693c4fef8cfbea2b87035a/research/hardy-rule118-clock-winding-primitive-necklaces.md) averages over Fibonacci densities. Use the [fixed-density ring census](https://github.com/eliottcassidy2000/math/blob/d31add5add701c7c3b5950c4a916c4c59abc89db/research/littlewood-rule118-golden-seam-density-rank-clock.md) to keep the number k of dominoes fixed. Let a=N−2k>0 be the number of monomers. With one monomer distinguished, the lengths r_1,...,r_a of the domino runs are uniform weak compositions of k. The number of advances is
`
W = a + Σ floor(r_i/2).
`
Distinguishing and subsequently forgetting a monomer does not bias the winding, because every labeled word at fixed density has exactly a choices of marked monomer.

**Bulk.** For k/N in a compact subinterval of (0,1/2), the three winding residues are equidistributed with exponential error uniform on that subinterval. Indeed for ω a nontrivial cube root of unity the single-run generating function is (1+z)/(1−ω z²) after factoring out the common ω^a. Use the coefficient circle of radius r=k/(k+a). The untwisted generating function is 1/(1−z); by Stirling the untwisted coefficient is comparable to r^(−k)(1−r)^(−a)/sqrt(N). Uniformly for r in the given compact range,
`
max_|z|=r |(1+z)/(1−ωz²)| ≤ ρ/(1−r),   ρ<1.
`
Equality in the separate triangle bounds would require both z>0 and ωz²>0, which is impossible. Continuity on the compact range gives the gap. Cauchy's coefficient bound then gives a relative error O(sqrt(N)ρ^a). For primitive words the same conclusion holds: a proper-period word at the same density is a repetition of a word of length at most N/2, with the same density, so its count loses an exponential factor by the same binomial entropy estimate. On the interior the density entropy, with p=k/N, is therefore
`
h(p) = (1−p)log(1−p) − p log p − (1−2p)log(1−2p).
`
The admissible clock phase does not change this large-deviation rate.

**Dilute edge.** If a→∞ and k/sqrt(a)→c in [0,∞), the centered winding W−a converges in law to Poisson(c²), and the three centered residues converge to that Poisson law reduced modulo 3 (not to uniform for finite c). Let X count the runs with at least two dominoes. The probability any run has at least three dominoes is at most a·(k)_3/(k+a−1)_3, tending to zero; here (x)_j denotes the falling factorial. Hence W−a=X with probability tending to one. For any fixed j,
`
E[(X)_j] = (a)_j (k)_(2j)/(k+a−1)_(2j) → c^(2j).
`
This follows by subtracting two dominoes from each of j marked runs in the weak-composition count. These factorial moments give the asserted Poisson limit (the zero-mean case also follows from the first moment). In particular at k=o(sqrt(a)), almost every word has winding a mod 3. If a is nonzero mod 3, almost none of these dilute words lift at the original ring width even though the bulk fraction is one third.

The transition measures collisions of B tiles in named runs, not just the entropy or total number of ones. It concerns the stationary Rule 118 comparison, not the Rule 30 center.
