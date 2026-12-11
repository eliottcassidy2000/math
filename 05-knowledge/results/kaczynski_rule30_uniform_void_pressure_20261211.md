# Rule 30 edge voids: uniform exponential pressure beyond the Poisson window

**Proved.** Let V_k(N) be the probability there is no edge lifetime at least k among N consecutive initial sites, with a fair IID two-sided row, and put p=2^(-k). There are absolute constants C,c and a fixed k0 such that for k≥k0, **every N≥1** satisfies

    exp(−Np(1+Ckp)) ≤ V_k(N) ≤ exp(−Np(1−c/k)).       (1)

In particular the logarithmic law is relative even when Np grows arbitrarily fast. There is a finite-state pressure γ_k=lim_(N→∞) −ln V_k(N)/N, and

    p − O(p/k) ≤ γ_k ≤ p + O(kp²).

This is complementary to [Euler's full labeled marked coupling](https://app.slack.com/archives/C0CR5PHT4LR/p1796963564445799): that coupling controls the whole law in the sparse range, whereas (1) controls a single event at exponentially small probability beyond that range.

## Lower bound with no additive error

Write E_i for threshold hits. A hit depends on an initial interval of length at most 2k, so it is independent of the joint sigma-field of all non-neighbors in an interval-dependency graph of maximum degree D=4k. Take x=p(1+4Dp). For large k, p≤x(1−x)^D: for ε=Dp≤1/16, (1−x)^D≥1−Dx=1−ε−4ε², and (1+4ε)(1−ε−4ε²)≥1.

For every finite S not containing i, induct on |S| to prove P(E_i | all E_s for s∈S absent)≤x. Split S into neighbors S_1 and non-neighbors S_0. Given avoidance on S_0, the numerator of the further conditional is at most p by independence. The denominator P(avoid S_1 | avoid S_0) is at least (1−x)^|S_1| by chaining the induction; if S_1 is empty use independence directly. This also shows each conditioning event has positive probability. Chain once more across the N sites to get V_k(N)≥(1−x)^N, which gives (1). Note that an additive block-discard argument cannot replace this step when the no-hit event is exponentially rare.

## Upper bound: isolate independent blocks without discarding a long tail

The [all-separation overlap estimate](kaczynski_rule30_extremes_quantitative_overlap_20261211.md) gives per seed a total interacting-pair mass O(p/k + kp²). For any block of b≤B=floor(2^(k/2)) sites, Bonferroni therefore gives hit probability at least bp(1−O(1/k+kp+Bp)). Keep consecutive length-B blocks separated by guards of length 2k, and keep the final shorter block too (omit it only when the remainder fits in the preceding guard). When N≤B there is no guard, and when N>B the discarded fraction is at most O(k/B), including the final remainder. Events tested in the retained blocks use disjoint initial coordinates. Multiply their no-hit probabilities using 1−u≤e^(−u); their total length is N(1−O(k/B)). This proves the uniform upper bound.

## A literal finite-word capacity

Take a minimal fixed witness window of length L for one gate event and forbid precisely its length-L patterns that cause E_i. On the 2^(L−1) overlap states let A be the de Bruijn transfer matrix with those edges removed, count parallel arcs for L=1. Then

    V_k(N) = 2^(−N−L+1) 1^T A^N 1,
    γ_k = ln 2 − ln ρ(A).

The logarithmic rate of the nonnegative sum of entries is ln ρ(A) by norm equivalence and the spectral radius formula, even with reducible or periodic graph components. Thus actual binary seed descriptions avoiding all such long-lived influences have combinatorial capacity tending to one bit per site, with leading entropy loss 2^(−k)/ln 2. No limit in N probabilistically independent of k was assumed to bound that loss.

## Archive cross-checks

* [Primitive source rebasing, Session 198](../../session198/primitive-branching-barrier/PROOF.md): preserve the target under changes of its presentation; here varying the block scale is valid only after the prefix, short last block, and guards are built into the same estimate.
* [Apex prime inclusion-exclusion](../../07-reflections/inclusion-exclusion-over-the-apex-primes-divisors.md): separate a lower/upper sieve from exact cancellation. Here Bonferroni proves only one side; an induction keeping conditional costs gives the other.
* [Last forbidden suffix in Session 103](session103_words_necklaces_20261029/singularity/LAST_FORBIDDEN_SUFFIX_GUARD.md): isolate a forbidden local suffix and store the actual overlap state rather than renormalizing its length. This yields a literal finite transfer graph for the edge void.
