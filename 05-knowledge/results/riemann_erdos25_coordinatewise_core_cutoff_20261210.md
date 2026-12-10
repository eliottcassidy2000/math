# Prime-by-prime truncation grows the admissible Erdős #25 core to o(log X/log log X)

The [moving-core density theorem](erdos25_growing_prime_core_erdos_20261210.md) and [amortized cofactor improvement](gauss_erdos25_growing_core_amortized_cofactor_budget_20261210.md) require a bounded ordered outside gcd load and pay for a common cutoff on the *total* core part. That total cutoff is unnecessary. A CRT modulus only needs to contain each retained prime power separately. Pricing equidistribution and reciprocal loss in those same coordinates gives the larger sufficient core size

    |S_X| = o(log X / log log X).                            (1)

This remains a restricted density result, not a proof of unrestricted Erdős #25.

## Setup and the elementary budget

Use distinct moduli n_i and a single residue modulo each; a rule counts only at positive integers x≥n_i. Write U for the union of their unactivated profinite cylinders. For active rules n_i≤X write n_i=d_i m_i, with d_i the full S_X-part and m_i coprime to S_X. Assume every prime used by a fixed rule eventually belongs to S_X. In the lexicographic key (m_i,n_i), assume each rule with m_i>1 has sum of log gcd(m_i,m_j) over later active rules at most M log m_i, with M fixed. The core need not be nested.

Put L=log X, l=log L, k=|S_X|. From the amortized cofactor argument, for every fixed d the sum of 1/m_i over active rules with d_i=d is O_M(1+l). For completeness, for cofactors ≤2Y any prime p has multiplicity at most 1+M log(2Y)/log p (use the first occurrence in key order). Composite cofactors in [Y,2Y] then have O_M(√Y log(2Y)) occurrences, charging least prime factors, and their dyadic reciprocal mass is summable. For m_i=p prime, only O_M(1) copies of that cofactor occur: charge to the earliest of those with the same prime cofactor. Their total reciprocal mass is O_M(1+l). And m_i=1 occurs at most once for a given d by distinct full moduli.

## A divisibility box, not a size cutoff

Write Z=∏_(p∈S_X)(1−1/p)^(-1). By Mertens' product bound and the elementary size bound for the k-th prime, the worst set is the first k primes and Z≪log(k+2). (The same estimate follows from Euler products and the harmonic sum of primes; only its upper bound is used.) Choose

    P=(k+1)l^4,     B=8 log l,
    e_p=0                        if p>P,
        max(1, floor(B/log p))    if p≤P,
    Q_X=∏_(p∈S_X) p^(e_p).

Under the normalized reciprocal measure on S_X-smooth integers, valuations are **independent geometric**: the mass of v_p>e_p is exactly p^(-e_p−1). A union bound therefore gives the exact usable inequality

    Σ_(d smooth, d ∤ Q_X) 1/d ≤ Z Σ_(p∈S_X) p^(−e_p−1).    (2)

The terms p>P total at most k/P≤l^(-4). Among kept primes p≤exp(B/2), each p^(−e_p−1)<exp(−B), and there are at most exp(B/2) possibilities; among kept primes p>exp(B/2), use e_p≥1 and sum p^(-2) over all integers there. Thus the tail in (2) is O(l^(-4)). Deleting all active rules whose core part does not divide Q_X costs reciprocal mass O_M((1+l)Z l^(-4))=o(1).

At the same time,

    log Q_X ≤ k max(B, log P)
            ≤ k[log(k+1)+O(log l)] = o(L) under (1).

Fixed primes eventually satisfy p≤P and their exponents e_p→∞; even for bounded k, P→∞ and B→∞. Thus Q_X contains the lcm of each fixed finite prefix for all sufficiently large X. The point of keeping the full divisibility box is that a core prime of size comparable to k pays for **one** digit, not enough digits to manage the total-product tail of all small primes.

## Finish the density proof

Put R=log Q_X+log L and N_X=X exp(−2R). Keep rules with d_i|Q_X and n_i≤N_X. The remaining deleted rules with d_i|Q_X have outside cofactors m_i≥N_X/Q_X=Y=X^(1−o(1)). As in the original argument, composite cofactors in [Y,X] have O_M(√X L) occurrences and reciprocal mass O_M(√X L/Y)=o(1); prime cofactors have bounded multiplicity, and their reciprocal mass here is O_M((1+log(X/Y))/log Y)=o(1) by the prime upper bound on dyadic blocks. For each omitted rule its activated hit count is at most X/n_i, so both deletions cost o(X).

Every kept rule intersected with an arbitrary event modulo Q_X has counting discrepancy at most Q_X, by splitting into the permitted CRT residues. Summing over the kept rules costs at most N_X Q_X=o(X). Conditional on a core address, ordered gcd charging gives hit-count variance at most (1+2M) times the conditional mean λ. Hence the high-load region λ>H misses U in measure at most (1+2M)/H. For the low-load region outside a fixed prefix U_J, Cauchy–Schwarz gives a pointwise bound λ≤(H+1+2M)Pr(U∖U_J | core address); the prefix is already a Q_X-event. The integer count of this region is therefore at most X(H+1+2M)μ(U∖U_J)+o(X), using the uniform CRT discrepancy. Counting the high region and U_J gives the upper density μ(U) after sending X→∞, J→∞, H→∞ in that order. Finite-prefix periodicity gives the lower bound.

## Weighted version and limits

The cardinality condition is only a consequence. The same proof works whenever one can choose nonnegative integer digit caps e_p at each cutoff so that

    Σ_(p∈S_X) e_p log p = o(log X),
    (1+log log X) · Z · Σ_(p∈S_X) p^(−e_p−1) = o(1),

and the resulting Q_X eventually contains each fixed prefix period. This allows a large formal S_X if its inactive primes are cheaply omitted. More finely, the union bound can be replaced by the actual reciprocal mass of active rules not dividing the chosen core box. The outside coprimality and load are always with respect to the *original* S_X; inadmissible core digits are dropped, not silently moved into the outside load.

The period bound still forces log Q_X=o(log X) in this proof, and this does not claim (1) is necessary. Extending to genuinely linear log-period likely needs carrier bounds or direct count estimates for the *late* prime cofactors, not another Rankin exponent. Compare the archive's [Carmichael fiber separators](https://github.com/eliottcassidy2000/math/commit/47b0a4ce) and [Ferrers local cut transport](riemann_ferrers_exact_square_log_transport_constant_20261210.md) for separate situations where a per-coordinate budget avoids paying for an entire joint catalog. They do not imply the density estimate.
