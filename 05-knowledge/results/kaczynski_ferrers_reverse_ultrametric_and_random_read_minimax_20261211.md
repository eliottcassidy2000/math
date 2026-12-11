# Reverse metric entropy and optimal uniform reads of a Ferrers packing

[Euler's last-disagreement transfer](https://app.slack.com/archives/C0CR5PHT4LR/p1796966939293139) gives distance Θ(ρ^(k−i)L^i) between orientation words of length k that last differ at bit i, where L=1+√2 and ρ≈2.20556943 solves ρ³−2ρ²−1=0. The physical board has N=Θ(L^k) positions. Two consequences are a high-dimensional reverse-address ultrametric and a sharp randomized read budget. Both use that transfer estimate; neither claims an unmarked recovery law for all tournaments.

Put R=L/ρ>1. On the code, ordinary Hamming distance is bilipschitz, with constants independent of k, to the ultrametric ρ^k R^i (zero on the diagonal). Indeed the largest differing index of a pair is at most the larger of those of the other two pairs in any triple. A ball of level i fixes exactly the last k−i orientations and has 2^i points. Thus between the minimum-distance and diameter scales, a physical Hamming ball of radius r contains, up to constants and truncation to [1,2^k],

    (r/ρ^k)^(log 2/log R)

codewords, uniformly in its center. The same level partition gives upper and lower covering counts Θ(2^k/(r/ρ^k)^(log 2/log R)) in the intermediate range. It also gives a uniform multiscale packing bound: the number of i-level balls inside a j-level ball is exactly 2^(j−i). This differs from the order in which numerical height reads the address.

## Uniform random reads are minimax optimal at the scale of the closest pair

For nonadaptive iid uniform physical queries, with replacement, and up to t adversarial corruptions after the queried positions are known, the query count needed for per-transmitted-word failure probability at most δ≤1/4 is

    Θ(R^k [t + log(1/δ) + 1]).

The hidden constants are independent of k,t,δ. This is specifically a uniform-positions statement; an intentionally placed marked probe can use the code structure and has a different budget.

For the lower bound choose one pair whose last difference is i=1. Its relative physical distance ε is Θ(R^(−k)). The number B of sampled comparisons distinguishing the pair is Bin(m,ε). If B≤2t, the adversary can make a single reply vector within t corruptions of both noiseless vectors on the same sampled positions, by splitting the B differing positions. Thus the sum of the two word-wise failure probabilities is at least P(B≤2t), even for a randomized decoder. The requirement P(B≤2t)≤2δ gives both mε≥(1−2δ)(2t+1) (by Markov on the complementary event) and (1−ε)^m≤2δ (the zero-detection event). This proves the claimed lower order for sufficiently large k. Trivial tiny boards are immaterial to the asymptotic scale.

For completeness, for a fixed word exactly 2^(i−1) rivals last differ at i. Their sampling mean is at least c m R^(i−k). Take m=C R^k(t+log(1/δ)+1). A binomial lower-tail bound gives at most exp(−c' C R^i(t+log(1/δ)+1)) per rival for ≤2t differences. Summing against 2^(i−1) costs ≤δ with C sufficiently large: R^i grows exponentially, and the infimum of R^i/(i+1) is positive. Nearest sampled-codeword decoding is correct whenever no rival falls within that difference radius. The resulting lower and upper together explain why a factor k belongs neither in the word-wise random guarantee nor in its converse.
