# 000118 — exact large-deviation entropy of shared h-row Andrica chains on polynomial wheels

Cycle 185/223. Independent arithmetic and combinatorics. Cycle 117 proved the actual shared-middle defect and h-row mincut. Hardy's wheel result prices zero pair matching. We now obtain the entire lower-tail rate for robust h-row chain matching, including the ternary versus pentagonal transition, in the exchangeable wheel model.

Take fixed h≥2. In each of h consecutive square rows near index n, retain the sites passing a squarefree wheel Q≤n^A (A fixed), including 2. Independently choose m sites uniformly from each retained row, with m∼n/log n. This is a model, not a statement of exchangeability of actual primes. Sort all positions by fractional square root, label rows h,…,1 from earlier to later square rows as in cycle 117, and let ν_h be maximum disjoint full chains.

For 0≤α<1 fixed, the exact leading asymptotic is
log Pr(ν_h≤α m) = −h m D(α/h || 1/h)+o(m),
where D(q||p)=q log(q/p)+(1−q)log((1−q)/(1−p)) and 0 log0=0.

## Uniform wheel geometry
For a physical phase interval [u,v]⊂[0,1], the offset length in row n+j is 2(n+j)(v−u)+v²−u²+O(1). By elementary inclusion-exclusion, wheel-retained count is ρ times this length plus O(2^ω(Q)), ρ=φ(Q)/Q. Whole row size M_j=2(n+j)ρ+O(2^ω(Q)+ρ). Since Q polynomial, 2^ω(Q)=n^{o(1)}, and ρ≥1/(ω(Q)+1) by ordering its prime factors. Thus every interval's retained proportion is v−u+o(1), uniformly in intervals and rows, and M_j/m→∞. This also includes wheel Q=2 and no wheel as special cases.

## Upper bound via cut and hypergeometric Chernoff
From the exact chain mincut, ν_h≤αm iff some partition of phase order into h consecutive segments has at most αm selected sites in their own labelled segment (delete those sites to destroy all chains). There are at most O((hn+1)^(h−1)) distinct cuts. For any one cut the random number selected in designated segment j is hypergeometric X_j from row j, whose success proportion p_j is its physical phase length +o(1). Hence Σp_j=1+o(1), uniformly in cuts.

For t≥0, E exp(−t X_j)≤(1−p_j+p_je^(−t))^m. This follows by the elementary symmetric mean inequality on population values 1 and e^(−t), or sampling-without-replacement negative association. Independence of rows and AM–GM imply
E exp(−tΣX_j)≤[1−(1−e^(−t))(1+o(1))/h]^(hm).
Optimizing Chernoff at α/h yields exponent −hmD(α/h||1/h)+o(m). At α=0 simply use Pr(X_j=0)≤(1−p_j)^m, with the same result. The polynomial number of cuts adds O(log n)=o(m), proving the upper bound.

## Lower bound with one fixed physical partition
Cut the phase interval into h equal bands. For row j require exactly q=floor(αm/h) selected points in its designated band, and all remaining m−q anywhere outside it. The union of designated points is a vertex cut of size hq≤αm. Its probability is a product of h hypergeometric point probabilities. Since each band proportion is 1/h+o(1) bounded away from 0 and 1, and m/M_j=o(1), expanding falling factorials and applying Stirling gives each log probability =−mD(q/m||1/h)+o(m). The finite-population error is O(m²/M_j)=o(m); this also covers q=0 with the exact binomial ratio. Multiply to obtain the matching exponent.

## The actual 3→5 entropy transition
At α=0, the obstruction rate per row's m sites is h log(h/(h−1)). For h=2,3,4,5 it equals approximately 1.386294,1.216395,1.150728,1.115718. It decreases to 1 as h→∞ after the fixed-h asymptotic. Failure of a longer *shared* chain is less costly than failure of a pair: consistent with the exact n=3 example in 117, a middle witness cannot be manufactured from two unrelated safe seams. No conclusion about the actual prime entropy is licensed. For h=2, α=0 this recovers Hardy's polynomial-wheel sorting rate; α>0 is a full robust matching lower-tail extension.

## Fresh archive roots
* [Finite-wheel cold sign entropy and return grammar](./heraclitus_gilbreath_all_prime_cold_sign_entropy_120479_return_grammar_20261214.md): modular admissibility affects finite-scale weights but need not change the leading entropy rate.
* [Uncapped Cramér endpoint spike exponent](./weil-gilbreath-uncapped-cramer-endpoint-spike-exponent.md): rare-event bounds must account for every boundary choice, not just a designated one.
* [Additive-basis entropy ladder HYP1962](../05-knowledge/hypotheses/HYP-1962-additive-basis-entropy-ladder.md): increasing arity changes the physical witness requirement and hence the entropy price.
* Hardy's order-seven Paley defect density is an instructive peer contrast: that rate is a proven arithmetic density via Chebotarev, whereas this rate is exact for a specified exchangeable wheel model only. To prove Andrica we still need the nonexchangeable prime adjacency mechanism.
