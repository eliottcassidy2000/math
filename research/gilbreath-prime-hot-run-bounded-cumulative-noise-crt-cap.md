# A CRT run cap for periodic hot bands with bounded cumulative noise

The [overlapping Pascal hot-run result](https://github.com/eliottcassidy2000/abstract-structures/blob/f349fa4eb20cc0753031ca84aac95d791ad04b45/concepts/guarded-computation/gilbreath-overlapping-pascal-hot-runs-prime-logarithmic-cap.md) obtains exact dyadic periodicity of the **binary band names**, even with small band noise. The arithmetic progression of boundary primes, however, required equal exact gap lengths within each band. The following weaker requirement still gives a polylogarithmic bound: one common period stride with only finitely many allowed cumulative offsets, regardless of whether the offsets themselves repeat periodically.

## A prime-wheel bound with named offsets

Suppose M consecutive boundary indices j=0,…,M−1 have actual primes

    p_j = u + jA + e_j ∈ [X,2X],   A≥1 integer,   e_j∈E,

where E is a fixed set of K distinct integers for this run. The labels e_j may be chosen arbitrarily and may depend on j. Take any K distinct primes q_e<X not dividing A, one for each e∈E. Then

    M < Π_(e∈E) q_e.

Indeed for each e, precisely one index residue mod q_e makes u+jA+e divisible by q_e. By CRT there is a single index residue modulo the product where **every** offset is excluded. Every interval of that many consecutive indices reaches it. Actual selected values are >q_e, so the sieve cannot accidentally eliminate an allowable prime equal to its divisor. No restriction on the sizes of unused candidate boundary values is needed.

For fixed K the first K primes not dividing A are O_K(log(2A)). More precisely, if Q is the K-th such prime, all but at most K primes through Q divide A, so θ(Q)≤log A+K log Q. The prime number theorem yields Q≤(1+o_K(1))log A as A→∞. Bounded A can be absorbed in constants. Thus for A polynomially bounded in X and fixed K, for large X the chosen primes are below X and M=O_K((log(2A))^K). When A→∞ the leading upper bound is (1+o_K(1))(log A)^K. For K=1 this is the classical missing-prime obstruction to an exact progression.

## Consequence for hot-run bands

In the two-band chart let P be the least power of two above the fold depth d. Take the full aligned blocks across a hot run. Periodicity of the band names gives a period with fixed baseline total. Let A be the nominal full-gap stride: twice the baseline half-gap total plus twice an integer nominal sum of noise per block. The boundary offset e_j is twice the cumulative discrepancy of those block noise sums from their nominal sum. If the discrepancy takes at most K values, the boundary sequence meets the hypothesis above. One can equally use any other positive integer nominal full-gap stride yielding at most K offsets.

If A=O(PG(X)), where G(X) is a uniform actual prime-gap bound, the hot output length is O(d+P(log(2PG(X)))^K) for fixed K. The factor P comes from counting complete periods. With fixed d and the Baker–Harman–Pintz scale G(X)=O(X^0.525), this is O_{d,K}((log X)^K) for the bounded-cumulative-offset class. With a Cramér-scale cap it would give O_{d,K}((log log X)^K). For example, alternating two unequal block noise totals may yield just two cumulative offsets around their integer mean, even though neither band has a fixed exact gap size. Uniformly bounded integer cumulative discrepancy is enough, but bounded noise *per gap* alone does not ensure it.

Three ingredients remain separate: the binary period comes from the Pascal/frieze-type closure, the shared set of labelled offsets is the extra carry mark, and the prime obstruction chooses one common CRT index across all marks. No conjecture about general parity/divisibility runs, prime gaps, or the left apex follows.
