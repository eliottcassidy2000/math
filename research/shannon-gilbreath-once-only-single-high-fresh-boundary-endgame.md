# A fresh-boundary endgame: all-depth once-only one-lie interval searching

This closes the **asymptotic** once-only upper bound left in the [exact 18-read capacity computation](https://github.com/eliottcassidy2000/math/blob/257adac9a4c091e333549c815959c2b047fc42e8/research/shannon-coarse-single-high-once-only-adaptive-ulam-capacity.md) and matches the order of the [binary transition-debt lower bound](https://github.com/eliottcassidy2000/math/blob/fbd05041f8d1863b6dcb66666902fb26fa3961a5/research/shannon-gilbreath-binary-adaptive-transition-debt-loglog-lower.md). It gives a uniform constructive policy, not exact Pelc capacity at all sizes.

**Theorem.** For a single hidden site among K ordered slots, K≥512, membership in proper contiguous intervals, at most one silent lie, and no physical interval reread, put h=ceil(log₂ K). All locations can be reconstructed within
[
h+2+\lceil\log_2(2h+4)\rceil
]
queries. Thus the worst-case full-location cost is log₂K+log₂log₂K+O(1). For a nonconstant binary target with 2r cyclic monochromatic runs, compress every run to one site and use the same policy (K=2r). The binary-only worst-case cost is consequently
[
\log_2 r+\log_2\log_2 r+O(1)
]
even when physical rereads are prohibited. The previously proved transition-debt lower bound applies to the original binary color word regardless of the run lengths. Small K are finite exceptions to the chosen convenient numerical threshold, not to the asymptotic statement. K=2 cannot correct one lie in the minimal physical menu.

## Main phase: split both budgets

Let A be the candidates consistent with every reply so far and B those consistent with exactly one wrong reply. Keep the cyclic order of the physical slots, omitting eliminated slots from the support. A and B can be maintained as two contiguous runs in this compressed cycle. A circular interval across their common boundary can select any prescribed number from each run; if its arc wraps, query the complementary linear physical interval and invert the returned bit.

As long as |A|≥2, choose the two counts within one of their halves. On either reply the new A is a contiguous piece of the old A. The new B consists of the old B matching the reply plus the old A on the opposite side, which become one cyclic run around the new A after deletion of the other candidates. Each main query strictly splits A. **It cannot be a reread**: every current A candidate agrees with each earlier physical answer, so every previously read interval is constant on A, whereas the new query is not.

If a_j and b_j are their respective sizes after j main queries, a_j lies between floor(K/2^j) and ceil(K/2^j), and
[
b_{j+1}\le\lceil b_j/2\rceil+\lceil a_j/2\rceil\le(b_j+a_j)/2+1.
]
From b_0=0, induction gives b_j≤jK/2^j+3. Stop as soon as a_j≤1, which occurs at some j≤h. In fact a_j=1 (all splits of A≥2 are nontrivial), so K/2^j<2, and b_j≤2h+3. The surviving support has at most 2h+4 sites. If only one site is left, stop at once.

## Endgame: spend empty physical boundary choices, not repeated reports

The surviving support divides the original cyclic order into at most 2h+4 empty gaps. A gap here counts cyclic physical interval *boundary positions*, including the boundary immediately next to a surviving site. Their lengths sum to K, so choose a gap with G≥ceil(K/(2h+4)) boundary positions. Use that gap as the virtual start of a linear order of the surviving support.

Every nontrivial prefix test in this new order has G distinct physical realizations: move its starting boundary anywhere within the chosen empty gap, keeping its other boundary fixed. Its effect on every surviving candidate remains identical. The corresponding unordered cyclic boundary pair determines a linear interval up to complement; ask the linear representative (possibly invert answer). Different starting boundaries give distinct physical intervals because the other boundary is outside this gap. Hence even repeated *logical* threshold tests can be implemented without a physical reread. For K≥512,
[
G\ge h+2+\lceil\log_2(2h+4)\rceil .
]
For h=9 this follows from K≥512. For h≥10 use K>2^(h−1), verify at h=10, and note that 2^(h−1)/(2h+4) grows by a factor 2(h+2)/(h+3), whereas the right side grows by at most two per h-step. Thus each endgame query can choose an unused realization even including all earlier main queries. Elimination of more candidates cannot invalidate the chosen gap.

All candidates except the unique A site have used their lie. In the virtual order ask the two threshold tests immediately before and immediately after that A site. These are nontrivial unless A is an end site; a logically constant threshold can be supplied truthfully internally instead of paying for it. With answer bits ordered as prefix-membership:
- A's truthful pair is (0,1).
- Any B site to its left has pair (1,1).
- Any B site to its right has pair (0,0).

If (0,1) is observed, only A remains. If (1,1) or (0,0) is observed, all remaining candidates, including A if feasible, have used the lie; their number is at most b_j+1≤2h+4. The fourth pattern (1,0) is impossible under the model. Finish by ordinary truthful binary search, using fresh physical representatives from the same gap for every threshold. No more than 2+ceil(log₂(2h+4)) endgame reads are needed. This proves the theorem.

## Why this is a different information scale

The once-only restriction acts on physical intervals, not the induced subset of surviving candidates. A large erased gap therefore supplies a bank of equivalent but unused read addresses. No extra knowledge of the hidden location is assumed; the gap is determined by the reported transcript. For the binary target, choose whole monochromatic runs during the initial compression; every distinct virtual interval in run order maps to distinct physical boundary choices, so the same once-only proof transfers. For actual primes the latent high-slot model still must be justified from the prime seed.

The all-m exact once-only capacity is a finer open question; our 18-read computations show the classical unrestricted capacity is attainable through that depth.
