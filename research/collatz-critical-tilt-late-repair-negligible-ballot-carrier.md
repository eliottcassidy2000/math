# Late unequal-slope repairs are negligible even conditioned on a critical ballot carrier

This strengthens the [unequal-slope shadow theorem](https://github.com/eliottcassidy2000/math/commit/4f0a2fb524f157a723c0e26e9c057c1109c228a6) in a different direction: an unconditional fair-Haar bound is not enough to control an exponentially rare forward survivor. We instead charge the actual critical tilted probability measure and transfer on one fixed total-cost fiber. It is a statement about formal finite necessary carriers, not an existence theorem for a divergent Collatz seed.

Let L=log_2 3, λ=1/L, q=1-λ. Under the critical tilted law Q each primitive quotient token h>=1 has probability λ q^(h-1); its mean is L. Under the original conditional primitive Haar law P a token has probability 2^-h. Keep the same independent initial mod-9 mark and the common twelve-one prefix with five surviving marks {0,1,3,6,7}, checked in [the finite all-ones carrier](https://github.com/eliottcassidy2000/math/commit/fa43279118b472844e954c7abf146a2328a61b22).

## 1. Shadow address probability under Q

For a fixed 3-adic terminal in 1+3 Z_3, the inverse token class test modulo 9 is 2^h u = 3+2^e(h) mod9. For the three possible residues u=1,4,7 mod9 the allowed sets of h mod6 are respectively {4,5}, {2,3}, {1,6} (order irrelevant). Thus their Q row masses are

    λ(q³+q⁴)/(1-q⁶) = 0.04353442576064416...
    λ(q+q²)/(1-q⁶) = 0.31960587260128887...
    λ(1+q⁵)/(1-q⁶) = 0.6368597016380669... = m_*.

The shadow proof applies verbatim with any product gap law: the integrality argument is algebraic and repeated inverse summation costs at most the largest row mass. Set M=floor(L(j+w)), K=1+floor(log_3 M). The probability under Q of any physical unequal-slope repair after j shared tokens with reference and rival block lengths at most w, reference terminal slope-guarded, is at most

    w * (sum_{r=1}^w binom(M,r)) * m_*^max(0,j-K).

The rival word count comes from the actual duration cap; Q weights of reference blocks still sum to at most 1 and the shared prefix must satisfy the fixed shadow address. No probabilistic independence between old guards and repairs is invoked. For a deterministic width schedule w(j)=o(j), this bound is exp(o(j))m_*^j. Since -log m_*=0.4512058962741203..., for all sufficiently large j the bound is <=exp(-0.4j). (The starting cutoff can depend on the width schedule.)

Even equal-slope repairs can be omitted in this late sublinear regime. Equal slopes imply equal lengths and durations by unique factorization. A strict physical block substitution of b tokens after j prior ones requires 2^E>2*3^(j+1) by carry divisibility. Yet the reference slope cap and total prefix cost>=j give E<=(L-1)j+Lb; these inequalities are incompatible when b=o(j). See the sharper [physical late-block wall](https://github.com/eliottcassidy2000/each-problem/commit/aecd331b03c0e0717f56be183dc6c7528f258a6f).

## 2. Joint deletion on a single critical cost fiber

For N=12+n, fix the 12 unit tokens and the five allowed marks. Take n further tokens with total cost s=floor(Ln) and every partial cost <=L times its length. The old 12-trit rival guards are inert after the prefix: its slope deficit is >=12(L-1), and a rival of width <=12 costs at least its length.

There are binom(s-1,n-1) total positive compositions, and at least a 1/n fraction have the prefix fence (rotate at a maximum of the partial sums of h_i-L). On this endpoint every composition has Q-probability λ^n q^(s-n). Stirling gives a lower bound c*n^-3/2 for the entire fixed-prefix, fixed-total, ballot event under Q, with c>0 independent of n (including its constant prefix/mark mass). This uses actual composition counts, not independent conditional phases.

Now delete every local physical repair with width schedule w(j)=o(j) beginning at

    j >= ceil(4 log N)      (natural log),

and whose terminal reference prefix is within N. Their total Q probability, even *without imposing the ballot*, is <=sum_{j>=4 log N} exp(-0.4j)=O(N^-1.6)=o(N^-3/2). Thus their union deletes only o(1) fraction of the particular Q-selected event. Equal-slope replacements in that region are deterministically impossible. Crucially, the fixed total cost gives an exact constant likelihood ratio P/Q across the entire selected event, including the survivors. The relative deletion bound therefore holds under P as well. In fact the P mass of this surviving fixed-cost subcarrier is >=c' N^-3/2 exp(-IN), with I=0.054979472810817..., extending the [sharp bare ballot order](https://github.com/eliottcassidy2000/math/commit/12ae4b79605d8b3f1aacd5fca6ac1ab69728684c). That theorem also supplies the matching upper bound for the whole screened carrier. Consequently **the exponent and the whole N^-3/2 order are unchanged** by deleting all these late unequal-duration/unequal-depth repairs in addition to the fixed-width guards. The cutoff can be C log N for any C>1.5/(-log m_*), using a suitably small slack in the exponential estimate; 4 is convenient. More generally any Q-selected event of polynomial mass >=N^-A admits the same argument with C>A/(-log m_*), when its P/Q likelihood is constant or uniformly controlled.

This does not say early repairs are negligible. Nor does it apply to nonlocal rivals with no shared long prefix, a reference/rival width comparable to j, or a full exact-duration carry-winner test on all earlier prefixes. These distinctions are the reason the small unconditional shadow mass does not settle Collatz.

## Archive connections

[Plasma stopping-time digit law, pinned](https://github.com/plasma-ai/collatz/blob/356812b5f350b4c518d42897b2b8d17495ff7754/paper/parts/p03_long_parity_words/stopping_times_rates.tex) defines the critical geometric tilt with success 1/log_2 3. The [two-block endpoint ledger](https://github.com/eliottcassidy2000/math/blob/3a1bd8bbbc7ee06dcf32259d100ee00eda2049fe/04-computation/collatz_two_block_parallel_s596.py) preserves the shared integer carry. The [local-repair entropy barrier](https://github.com/eliottcassidy2000/math/commit/fa43279118b472844e954c7abf146a2328a61b22) concerns same-duration blocks and padding; here the exact Q measure makes the unequal-slope loss negligible on the actual cost fiber. The [all-order local block extension](https://github.com/eliottcassidy2000/math/commit/634e0660f248fb9d7b3c348d5b27c7bcca9670c8) replaces per-token caps by actual block durations. No pointwise descent follows.
