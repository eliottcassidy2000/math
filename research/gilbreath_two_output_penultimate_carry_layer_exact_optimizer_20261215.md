# The narrow Gilbreath address optimizer changes at the penultimate borrow layer

The [consecutive-start theorem](https://github.com/eliottcassidy2000/math/blob/e1824508aab3b11f65c3f27ab981d95ac7c295ef/research/nemenyi_gilbreath_consecutive_outputs_uniquely_minimize_mod4_carry_bank_20261215.md) settles mod 4 and the wide banks. At **width two** and depth N=2^k, the individual address layer allowing up to k−2 borrows has a different optimum: for k≥8 the two starts must be distance **two** apart, uniquely up to translation. For 2≤k≤7 distance **one** is uniquely best. This is an individual address layer; it does not assert that the sum of all active bit layers prefers skipped outputs.

Write M=N/4, and let S(u) be the permitted offsets in row u, 0≤u<N. The two-start address count at spacing h is 2Σ_u |S(u)|−F(h), where F(h)=Σ_u|S(u)∩(S(u)+h)|. In the full interval model (no borrow restriction), this overlap is B(h)=binom(N−h+1,2) for h≤N and zero above. Thus maximizing F minimizes the bank.

## The only missing offsets

The maximum k−1 borrows must run through every borrow position below the highest bit. The lowest bit starts the borrow, so u is even and j odd. The leading bit must stop it, so u=N/2+2w and j=1+2v with 0≤w,v<M. Every interior borrow continues iff w is a submask of v. These are exactly the holes. There are T=3^(k−2) holes in all rows (three allowed joint choices per bit), none on odd offsets paired with another hole at odd distance.

Set A(d)=Σ_{0≤v<min(d,M)} 2^popcount(v), and let P(d) count over all rows w the pairs of holes whose v-addresses differ by d. By inclusion-exclusion on endpoints of a possible pair,
    F(h)=B(h)−2T+2A(floor(h/2))+[h even] P(h/2).
The two boundary credits are equal under j↦u−j (binomial symmetry). The left one counts holes j<h, exactly A(floor(h/2)). The last term restores pairs of deleted endpoints counted twice. Complementing the lower (k−2) bits identifies the hole rows with ordinary submask rows. Thus P(d) is their zero-borrow overlap and P(d)≤P(1) for d≥1 by the linked consecutive theorem at width two; for k=2 the single-point rows give P(d)=0 directly.

## The unique competition is between distances one and two

For 3≤h≤2M, the extra boundary credits compared with h=2 are at most (h−2)M, while B(2)−B(h) is at least (h−2)(2M+1). Also P(h/2) cannot beat P(1). For h>2M the boundary credits have already saturated, P is zero, and B keeps decreasing until zero. Spacings beyond the full support have overlap zero. For k=2, F(2)>0 and F(h)<F(2) for every h≥3 by the formula (in particular at h=3); this also covers the edge case 2M=2. Hence h=2 is the unique maximizer among h≥2.

For h=1 vs h=2, the difference in full overlap is −(N−1), and the new boundary credits total 2. The hole overlap P(1)=(3^(k−2)−1)/2: split adjacent lower addresses v,v+1 by parity of v; even v contribute 3^(k−3), odd v reduce to the previous digit depth. Thus
    F(2)−F(1) = (3^(k−2)+5−2^(k+1))/2.
The sign is strictly negative through k=7, strictly positive from k=8 onward. At depth 256 and this address layer, consecutive starts use 33,152 sites, whereas spacing two uses 33,041. This counterexample concerns named read addresses on any sufficiently long tape, including unedited prime tapes. It neither computes the signs at those addresses nor says a skipped bank is cheaper when earlier bit layers are charged too.

[Replay](./gilbreath_penultimate_carry_pair_optimizer_replay_20261215.js) checks 1,012 spacings at depths 4 through 512.
