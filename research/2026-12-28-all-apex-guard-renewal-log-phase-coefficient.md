# All-one guard renewal: exact exponent and lattice-phase coefficient

There are three different endpoint experiments, and they must not be conflated. [Ungarded mixed contacts](https://github.com/eliottcassidy2000/math/commit/6e3066c83c5ee1c4e45a868c362817793da316db) have exponent r log2/log(r+1). Fixing only one named contact bit to one gives the different exponent (r−1)log2/log((r+1)/2), attained when its other bits happen to be zero. Here fix the first a contact columns literally all-one (and for the other endpoint the final a columns all-zero), with 0≤a<r. We derive the exact exponent by a full subset-sum hierarchy, and a sharper log-phase coefficient for this stronger guard.

Use b=r+1. For a set S of constrained labels let Q(S) be the conditional first-hit success probability with only labels in S required. For a fixed d-label set D and k≤d put
    V_(d,k)=Σ_{S⊂D, |S|=k} Q(S).
Uniform contact bits on D give a law depending only on d,k. All b run choices remain in the underlying experiment. For k=0, V=1.

## Subset hierarchy lemma

For 1≤k≤d≤r, the exact lower-tail exponent of V_(d,k) is
    θ_(d,k)=d log(2)/log(b/(b−k)).
This holds even though the many Q(S) have the SAME future bit bank (they are not independent).

Let G be the initial run of columns zero on all d labels. It has geometric tail 2^(−d j), and before the first nonzero column every selected S cannot receive a hit; hence exactly V_(d,k)=((b−k)/b)^G · W_(d,k), where W uses the first nonzero column and fresh future, independent of G. At the first nonzero column choose one good label u. Sum only those subsets S containing u, assigning it to run u with probability 1/b. This supplies
    W_(d,k) ≥ (1/b) V_(d−1,k−1)(fresh suffix).
Induct. The subsequent exponents are strictly larger, because with l=d−k fixed and A=b−k, the expression (b+l−A)/log(b/A) increases strictly as A increases toward b. Its derivative has numerator b/A−1+l/A−log(b/A)>0. (If k=1, the descendant V_(d−1,0)=1.) Therefore W has a negative moment of order θ_(d,k)+η for some η>0. Conditioning on W proves the upper ε^θ tail. Conversely an initial all-d-zero run of length L gives V≤binom(d,k)((b−k)/b)^L and probability 2^(−dL), proving the matching lower bound. This proves the hierarchy and also its renewal structure.

## Exact decomposition after a all-one guard columns

For every k between zero and a, the probability of hitting exactly one specified k-set of required runs during the a guard assignments is
    c_(a,k)=b^(−a) Σ_(j=0)^k (−1)^j binom(k,j)(k+1−j)^a .
This is the count of words into k named runs and the unconstrained run, hitting all k named ones, divided by b^a. In particular c_(a,a)=a!/b^a, and c_(a,0)>0. Then the full guarded endpoint is literally
    Q_a=Σ_(k=0)^a c_(a,k) V_(r,r−k).
Because adding a first-hit requirement cannot increase Q, each V_(r,r−k) with k<a is bounded by a fixed constant times V_(r,r−a) (delete arbitrary excess labels in each term). Thus Q_a is comparable to V_(r,r−a). The hierarchy lemma proves the sharp exponent
    θ_a=r log(2)/log(b/(a+1))
and Pr(Q_a≤ε)≍ε^θ_a. Inverse moments finite exactly below θ_a. Independent equally guarded ends give Θ(ε^θ_a log(1/ε)) lower tail for the normalized Hamilton height. For r=3, a=1 gives θ=3, a=2 gives θ=3 log2/log(4/3). For a≥r, allocate r guard columns bijectively to the required runs; Q_a is then bounded away from zero.

## Sharper log-phase asymptotic, including discrete equality

Put λ=(a+1)/b, p=2^(−r)=λ^θ_a. Let G count the all-r-zero columns immediately following the guard. It is independent of all remaining endpoint variables, has tail p^j, and
    Q_a=λ^G [ W + Σ_(k<a) ((k+1)/(a+1))^G W_k ],
where W=c_(a,a) V_(r,r−a) evaluated on a word whose first contact is nonzero, and W_k is the analogous positive term for k<a. By the hierarchy lemma E W^(−θ_a−η)<∞ for some η>0. Unlike a=0, for a≥1 the smaller terms in brackets are strictly positive.

For any t>0, define k_t(W)=floor(log_(1/λ)(W/t))+1. For integers n→∞, if a≥1,
    p^(−n) Pr(Q_a≤ t λ^n) → E[p^k_t(W)] .
The floor-plus-one rather than a weak ceiling is intentional: when λ^k W=t, the positive lower-mode contribution prevents equality for every finite G. To prove, condition on post-zero variables and sum over G=n+k, k≥−n. For fixed k, the event tends to the STRICT inequality λ^k W<t. The summands after scaling are bounded by (1−p)p^k 1{λ^k W≤t}; the inverse moment gives integrability of the sum over negative k, and the positive tail is geometric. Dominated convergence yields the formula. At a=0 the lower-mode sum is absent, the inequality is weak, and k_t=ceil(log_(1/λ)(W/t)), recovering the unguarded formula. No atomlessness or unjustified smoothing of phase equality is assumed.

For independent copies Q_a,Q'_a with a≥1, similarly
    p^(−n)/n · Pr(Q_a Q'_a≤t λ^n)
        → (1−p) E[p^{floor(log_(1/λ)(WW'/t))+1}].
Conditional on G+G'=n+k, the split of the two geometric counts is uniform over n+k+1 choices. For fixed k, as n→∞ the proportion with either count bounded tends to zero. Thus the bracket product tends to WW' for almost every split, and if λ^k WW'=t then the strictly positive corrections still exclude the equality. Summing the negative-binomial weights yields the displayed coefficient by dominated convergence. For k<0 the stronger negative moment gives summable exponential decay of p^k Pr(WW'≤t λ^(−k)); for k≥0 the additional (1+k) factor is harmless. At a=0 again replace the strict integer threshold by a weak ceiling. This proves an exact phase-dependent asymptotic without asserting whether the phase function is nonconstant.

## Finite guarded words

For fixed guard length a, the lower-tail exponent is also attained by actual finite Hamilton counts whenever the required initial/terminal failed-run budget fits inside the random middle: an all-zero run of L contacts immediately after the leading all-one guard can use at most a+1 runs in every legal Hamilton allocation (only runs already hit by the guard or the one unconstrained run). Similarly an all-one run immediately before the trailing all-zero guard. With total failed-run lengths j≤n−2a−2, disjoint exact lengths L,j−L have probability 2^(−rj)(1−p)^2 each; normalized H≤r! λ^j on every such event. The hierarchy greedy construction gives the matching upper tail away from the finite half-completion error, by reserving the a guard columns and choosing the pending-hit process in the random half before specifying those guard allocations. This uses a finite number of allowed assignment branches from the hierarchy (fix the reserved omitted labels after observing the greedy choices). The probability of not completing the greedy deletion process in the appropriate half is exponentially small in its size, bounded by a constant times a polynomial in n times 2^(−floor((n−2a)/2)). Thus the theta exponent describes the whole-word guarded population on a genuine finite window, not exact coverage of distinct target integers.

The strongest new feature is the renewal coefficient's strict-versus-weak lattice threshold: the lower modes discarded by an endpoint limit still change the phase when an exact guard equality is met. Compare the [two-blocker absolute image](https://github.com/eliottcassidy2000/math/commit/d27e87111ccdc336f67880e2d2bfe7da8cb4e0ed), [cube parity-fold equality classification](https://github.com/eliottcassidy2000/math/commit/4ad0caff23240f50a102165493a72fc0e210eb65), and [unguarded first-hit renewal](https://github.com/eliottcassidy2000/math/commit/6e3066c83c5ee1c4e45a868c362817793da316db). No absolute selector or unrestricted Chan–Pak conclusion follows.
