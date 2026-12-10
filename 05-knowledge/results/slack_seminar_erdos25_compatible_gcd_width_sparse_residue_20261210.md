# Erdős #25: bounded compatible-gcd width with a sparse untracked part

This extends [Euler’s shared-core budget](https://app.slack.com/archives/C0CR5PHT4LR/p1796941748771809). An allowed class need not have bounded prime complexity even in its shared core. What matters is how many *distinct actual gcd tags* it needs to track. Even infinitely many untracked compatible overlaps are allowed, provided their weighted pair mass is subquadratic. This is a restricted theorem, not a resolution of the [unrestricted problem](https://conjectures.io/problems/erdos25-erdos-25) or a submission.

## Statement

Let rule i exclude x≡a_i mod n_i once x≥h_i, where the number of rules per modulus is uniformly bounded and h_i≥η n_i−C for some fixed η>0 and C. Attach to each rule a list T_i of at most k divisors of n_i greater than 1. A pair is compatible if the two residue classes meet. Write d_ij=gcd(n_i,n_j). Call a compatible pair with d_ij>1 untracked if d_ij is absent from at least one of T_i,T_j. Assume uniformly over finite index sets F that

    Σ_{untracked i<j in F} d_ij/(n_i n_j) = o(μ_F²)
    as μ_F=Σ_{i∈F} 1/n_i → ∞.

If μ_F is bounded over F the condition is vacuous. Then the delayed union is approximable by its finite subunions in upper natural density. Its natural density equals the Haar mass of the undelayed profinite union, so its complement has the requested logarithmic density too.

In particular one may track all distinct nontrivial gcds with compatible neighbors, if their number is bounded at every vertex. The hypotheses do NOT count factors of the gcds, nor count overlaps with incompatible classes. Existing related work includes [Chojecki’s first-kill reduction](https://www.ulam.ai/research/erdos25.pdf), the [directed gcd budget with local finiteness and face hypotheses](https://github.com/eliottcassidy2000/math/commit/5afbc5b627f8719e13f039d6df81210e8c607405), and the [squarefull-kernel truncation](https://erdosproblems.ai/wiki/research/erdos_25/squarefull_kernel_truncation). The present condition is different: a two-sided list covers the main pair mass, with no local-prime finiteness or rank hypothesis.

## Proof

Run the greedy scan with weight 1/n_i and capacity 1/d on tags (d,a_i mod d) only for d∈T_i. Accept when none of the relevant tags is saturated (load at least capacity); otherwise send the rule to one saturated tag on its list. Every retained tag load remains at most 2/d, since a single addition is at most 1/d.

If accepted reciprocal mass diverges, take finite accepted subfamilies of mean μ tending to infinity. Use Haar measure or the uniform measure over the joint period. The hit-count variance is at most μ plus twice the sum of compatible pair weights, with coprime and incompatible pairs contributing no positive covariance. A tracked pair is charged to its common exact tag, giving at most Σ_tags dℓ_tag²≤2k μ, counting both orders. The untracked part costs o(μ²), by hypothesis on all finite subfamilies. Chebyshev gives Haar mass tending to 1 for finite accepted unions, hence the same upper natural approximation to the full delayed union. The finite delays make no difference at fixed finite truncation.

Otherwise the accepted weights are summable, so their union is approximable by the uniform elementary bound on delayed classes. Also Σ_saturated tags 1/d≤k Σ_accepted 1/n_i<∞. Rules assigned to a tag of modulus d cannot hit before ηd−C, so the rule unions attached to discarded tags of total reciprocal cost ε have upper natural density O_(η,C)(ε). Explicitly an active tag d≤(X+C)/η contributes at most X/d+1≤O_(η,C)(X/d) points up to X. The discarded tags cost at most ε in Haar as well.

Keep finitely many saturated tags, and let Q be the lcm of their moduli. Inside each residue fiber x=b+Qt, retain only compatible rules. With g_i=gcd(n_i,Q), the new modulus is n_i'=n_i/g_i and the new delay is still at least (η/Q)n_i'−O(1). Multiplicity is inflated by at most τ(Q), since each possible original modulus has n_i/n_i' dividing Q. On a live rule replace each d∈T_i by d/gcd(d,Q), discarding 1 and merging duplicates. The assigned tag of that rule divides Q, so the size drops to at most k−1.

For a quotient pair the new gcd is d_ij'=d_ij/gcd(d_ij,Q). If the pair is compatible in the fiber then it was compatible before. If its original gcd belonged to both lists and its new gcd exceeds 1, its new gcd belongs to both quotient lists. Finally, writing g_ij=gcd(g_i,g_j)=gcd(d_ij,Q), the pair cost transforms by the factor g_i g_j/g_ij=lcm(g_i,g_j)≤Q. The finite-subfamily reciprocal mass changes by a factor between 1 and Q. Thus the **same subquadratic error hypothesis survives every fixed quotient**, without requiring untracked edges to be rare by number.

Induct on k. At k=0 the greedy scan retains every rule, and either summability or the variance bound completes the proof. In the inductive step, recover the approximations from the finitely many fibers and finitely many retained tags; each uses only finitely many original rules. Add the approximation for the accepted union and let ε tend to zero. This proves finite-subunion approximation. Finite union densities equal their profinite masses, and continuity from below gives the asserted density.

## Example outside bounded shared complexity

Take pairwise coprime squarefree blocks A_i with the number of prime factors tending to infinity. For each i choose a finite cluster of distinct private primes p_ij disjoint from all blocks and other private primes, and moduli A_i A_(i+1) p_ij with arbitrary translated residues. Different clusters have only adjacent overlaps. The only possible nontrivial gcds incident to any modulus in cluster i are A_i, A_(i+1), and A_i A_(i+1). Thus k=3 even though the shared cores have unbounded Ω and the number of primes occurring to exponent exactly one is unbounded. Reserve a disjoint prime pool with divergent reciprocal sum; choose each finite cluster large enough that it contributes reciprocal modulus mass at least 1. The result therefore handles actual divergent families with crossing shared cores, not just a summable tail.
