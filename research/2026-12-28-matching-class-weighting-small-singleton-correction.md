# First class-weighting correction with zero, one or two unmatched vertices

Complement [the singleton three-cycle correction](https://github.com/eliottcassidy2000/math/commit/1116099dd4f9e25e75ffa34bb6b5992214f55b45) for the marked matching model. Write r for the number of marked pairs and s∈{0,1,2} for unmatched sites. Let p=Pr(J>0) in the labeled law and p_orb in the uniform matching-preserving isomorphism classes. Define
    q=2^(-s)4^(-(r-1)), w1=rq,
    B=2 binom(r,3) 2^(-8r+16-4s).
Then, as r→∞ for each such s,
    p_orb-p ~ 15 B w1.
This is positive, of order r^4 2^(-10r). It is a correction due to an actual three-cycle of PAIR labels, rather than singleton labels. In particular it is much smaller than the labeled second surviving exponential order. It does not claim a global sign theorem.

## Burnside weights

Canonically name the endpoints of each pair by the internal arrow as in the cited paper. The ambient group is S_r×S_s, and conditional on a fixing permutation the bits on each orbit are independent. All automorphisms have odd order, so for s≤2 the singleton permutation must be trivial. A single 3-cycle on pair labels rotates the three internal pair slabs (4 bits each), costing 8 degrees of freedom; it rotates the three contacts to each of the r−3 fixed pairs, costing 8(r−3); it rotates the three two-bit contacts to each singleton, costing 4s. No other data are constrained. Total relative Burnside weight from these permutations is B.

All other nonidentity pair permutations move k≥5 labels. For 5≤k≤8, the crossing slabs to fixed labels alone cost at least (8/3)k(r−k) bits, since every nontrivial slab orbit has length ≥3. For k≥9 use all unordered pair-label edges: at least k(r−1)/2 are nonfixed (a setwise-fixed edge would have either two fixed endpoints or a prohibited transposition). The four-bit slabs thus lose at least 4k(r−1)/3 bits. Bounding the number of permutations of support k by r^k gives total remaining Burnside weight O(r^5 2^(-40(r-8)/3)) + O(r^9 2^(-12(r-1))) = o(Bw1). These estimates require no test of the matching-flip event.

## Conditional event under a single pair 3-cycle

Put R=r−3. All slabs between the R fixed pairs are independent as before. Each fixed pair has one shared four-bit slab to the moving triple rather than three independent slabs; its s singleton contacts are independent as usual. A specified fixed pair is a free singleton component exactly when it can be flipped alone. This needs its R−1 ordinary slabs and one shared triple slab to permit the flip (probability 1/4 for each) and all s singleton contacts to allow it (probability 1/2 each). Therefore its probability is 2^(-s)4^(-R)=16q. Two such fixed pairs have joint probability O_s(4^(-2R)): their shared ordinary slab must allow both independently (1/8), and all other constraints are independent. Inclusion-exclusion gives Pr(at least one free fixed singleton)~16w1.

To prove that this captures the entire leading term, use the existence of a successful nonempty flip support. For a support with j selected fixed pairs, the fixed-fixed crossing slabs alone cost 4^(-j(R−j)); internal selected-selected slabs must be simultaneously flip-invariant, each probability 1/4, giving an additional 4^(-binom(j,2)). There are at most eight choices of moving-triple subset. Summing over j≥2 is o(r4^(-r)): the exponent j(R−j)+binom(j,2) grows by at least R/2−1 up through R/2, and at larger j is Ω(R²). For j=0 and a nonempty triple support, every one of the R independent shared slabs must allow the flip on a moving pair (probability ≤1/4). Union bound ≤7·4^(-R)=o(w1). For j=1 with a nonempty triple support, each of the R−1 other fixed pairs requires its selected-fixed slab AND its shared triple slab to allow a one-sided flip independently. Hence probability at most 7R·4^(-2(R−1))=o(w1). The remaining j=1, empty triple, is precisely a free fixed singleton. Thus the conditional probability is asymptotic to 16w1.

Finally weighted Burnside gives
    p_orb = [p+B(16w1+o(w1))+o(Bw1)]/[1+B+o(Bw1)].
The [labeled component law](https://github.com/eliottcassidy2000/math/commit/8a1f1600b125ec9446e27e0449d4eada9484d50a) gives p~w1, so the difference is ~15Bw1.

## Typed connections

The moving-triple slab loss is a genuine orbit identification, not a heuristic independence change. Compare [simultaneous flip cycle index](https://github.com/eliottcassidy2000/each-problem/commit/079be24e98c49cc64bf0b4b7676cd833333173ca), where subsets are exact physical masks, and [two-reverser pair-orbit incidence](https://github.com/eliottcassidy2000/abstract-structures/commit/f72b07dc4916877d07c7dd02529a0c3ac4997e15). The leading correction for s≥3 is instead 3 times the singleton-three-cycle weight times w1. The finite witness's stabilizer and its changed conditional event law must both be retained.
