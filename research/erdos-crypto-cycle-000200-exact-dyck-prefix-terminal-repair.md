# Exact Hamming distance to Dyck paths: prefix and terminal charge

Cycle 44/223. [Source 200](https://github.com/anthropics/crypto-notes/tree/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000200-adaptive-coin-flipping-bound) motivates comparing a terminal majority margin with the entire prefix process. This is a standalone random-walk and ballot-path theorem, not an adaptive protocol/corruption result.

## Theorem
For any ±1 word of even length 2m, let S_t be its prefix sum (S_0=0), s=S_(2m) and d=−min_t S_t. Its minimum Hamming distance D to a Dyck word (all prefixes nonnegative, terminal sum zero) is exactly

    D = 2 ceil(d/2) + s/2 = h + [d odd],     h=d+s/2.

If the word is uniformly random, put C_j=binom(2m,m+j), zero when j>m, B_j=C_j−C_(j+1). Then the exact number of words of repair distance k is
`(k+1)B_k+(k−1)B_(k−1)` for 1≤k≤m+1, and B_0 for k=0. The mean is exactly
`E D=2m binom(2m,m)/4^m ~ 2√(m/π)`.
Unlike endpoint-only repair, the prefix obstruction survives as a second, named integer quantity.

## Deterministic proof
If u downward steps become up and v up steps become down, reaching endpoint zero requires u−v=−s/2. At a prefix attaining −d, even flipping u steps upward cannot add more than 2u, so u≥ceil(d/2). Hence u+v≥2ceil(d/2)+s/2.

Greedily flip each down step that would make the current repaired prefix negative. This uses exactly u=ceil(d/2): at any time the number of corrections is the ceiling of the depth of the most negative original prefix so far divided by two. The repaired path is nonnegative and ends at s+2u=2v. In its standard parenthesis matching it has 2v unmatched up-steps. Flip the last v unmatched up-steps to down. Once i of these have been encountered the original repaired path never drops below height v+i until the next selected step; subtracting 2i leaves at least v−i≥0. The terminal height is now zero. The two-stage repair uses at most u+v original flips, matching the lower bound (if a site were flipped twice it would contradict the lower bound). This gives a constructive optimal path.

## Exact enumeration
Write j=s/2. The reflection principle counts walks ending at 2j with min at least −d as C_j−C_(j+d+1) whenever d≥max(0,−2j), by reflecting the prefix through its first hit of −d−1. Subtract the analogous count for d−1 to get the number with min exactly −d:
`C_(j+d)−C_(j+d+1)=B_h` where h=d+j. At the boundary d=max(0,−2j), the invalid stricter count is zero and the same expression follows from binomial symmetry. Feasible j range from −h to h and 0≤h≤m. Of these 2h+1 endpoint types, h+1 have even d and h have odd d. This immediately yields the displayed distance distribution including the Catalan mass at zero.

For the mean, sum h(2h+1)B_h plus h B_h across h and divide by 4^m. The two sums combine to Σ_(h≥1)4h C_h, by the telescope of 2h(h+1) times B_h. Finally Σ_(h≥1) h binom(2m,m+h)=m binom(2m,m)/2, from the identity h C_h=m[binom(2m−1,m+h−1)−binom(2m−1,m+h)]. Thus the mean is exactly 2m C_0/4^m. Stirling gives the asymptotic stated.

## Independent controls
Exhaustive direct minimum Hamming distance to every Dyck word for all 5,460 binary words of lengths 2,4,6,8,10,12: exact formula and mean agree. At length 2 the distribution at k=0,1,2 is 1,2,1; at length 4 it is 2,6,6,2. These are finite checks, not evidence in place of the proof.

## Historical braid
- [September Catalan critical-spine blocks at q=4](https://github.com/eliottcassidy2000/math/commit/b2cfb11c2089ebb1312bf1f5c448d48ea43f3dda): this proves the full Hamming shell distribution around that Dyck family, not just its zero shell.
- [September ballot normalization correction](https://github.com/eliottcassidy2000/math/commit/ebc62e7d7d0f82380a927ddc8074cc5c94ba59dc): preserve the exact endpoint normalization. The reflected binomial difference depends on the coupled h, not simply the deficit.
- [July one-sided charge telescoping](https://github.com/eliottcassidy2000/math/commit/a1ce61846ae87f51db57f8b0b8f17a1f134fafac): here prefix and terminal charges differ, yet their signed binomial sum collapses to one central coefficient.
Euclid's two-arc Hamilton-path enumeration likewise retains named boundary losses rather than counting a whole run as one scalar. The arithmetic analogy is to the first-hit distinction in Collatz and Gilbreath; neither actual integer dynamics nor prime gaps are uniform random ballot words.
