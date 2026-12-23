# Sharp two-negative flexible margin threshold: a three-clock equality alias

Cycle 144/223; 000077 title only, independent finite combinatorics. Continue [076](https://github.com/eliottcassidy2000/math/commit/136c5208a134965e19e05293db841a47ef973ed6). For u=p+1, exactly two residue-one columns and z residue-zero columns, universal realizability holds iff z>=B-p+1, B=p(p-1)/2, all integer p>=3. Total threshold B-p+3. Equality coefficient histograms have exactly p cyclic phases, except p=2 mod 3 where exactly 2p occur (p>=5).

As in 076, the target coefficient list is unique up to common rotation. At phase t let S_t=sum_i[x_i+t]_p, n_t the number of p-1 residues. For negative budget 2, the maximum savings h_t in positive units is
    2p-2 if n_t>=2;
    p-1 if n_t=1;
    p-2 if n_t=0 and n_(t+1)>0;
    0 otherwise.
Indeed spending two negative units is either two distinct p-1 coordinates or one p-2 coordinate. Extra cancelling pairs do not help. M=min_t(S_t-h_t) is the exact positive budget for the target. Index phase by r such that S=M+r+p k_r with k_r>=0 as before. For r<p-1, zero k_r forces n_r=0 and k_(r+1)=1. For r<p-2, zero additionally forces n_(r+1)=0, hence k_(r+2)=2; and k_r=1 prohibits n_r>=2, hence k_(r+1)>=1.

Each zero not in the final two positions requires a distinct 2 two positions later. At most one zero is left uncharged among the last two because a zero at p-2 forces one at p-1. Thus sum k>=p-1. The clock mean again gives M=B-sum k, proving the upper bound.

Attainment and classification: equality requires exactly one uncharged zero, all high entries precisely 2 paired with those earlier zeros, remaining entries 1, so all internal zeroes start disjoint 012 blocks. A 1->0 transition is forbidden except at r=p-2 or at the seam. If the uncharged zero is at p-1, then k_0 cannot be zero: seam n_last=2+k_last-k_0 would be 2, saving 2p-2>S_last-M=p-1. Therefore the only word is 11...110. If uncharged zero is at p-2, it must be immediately preceded by 2, because 1->0 there would originate at p-3. Iterating backwards forces the word (012)^a 01, so p=3a+2. Both types satisfy the savings inequalities: reconstruct n_r=1+k_r-k_(r+1) internally, n_last=2+k_last-k_0 at seam; these are nonnegative counts summing to p+1 and the clock mean uniquely recovers S. Directly substituting confirms h_r<=r+p k_r at every phase, so M is attained. Each clock contributes p distinct translated coefficient histograms.

Exact exhaustive checks over all weak compositions through p=11 (also budgets 0,1,3,4 for future work; only budget2 claimed here):
- p=3: max M2=1, equality histograms=3, observed M0..M4=3,2,1,0,0
- p=4: max M2=3, equality histograms=4, observed M0..M4=6,4,3,2,1
- p=5: max M2=6, equality histograms=10, observed M0..M4=10,8,6,5,4
- p=6: max M2=10, equality histograms=6, observed M0..M4=15,12,10,8,7
- p=7: max M2=15, equality histograms=7, observed M0..M4=21,18,15,13,11
- p=8: max M2=21, equality histograms=16, observed M0..M4=28,24,21,19,17
- p=9: max M2=28, equality histograms=9, observed M0..M4=36,32,28,25,23
- p=10: max M2=36, equality histograms=10, observed M0..M4=45,40,36,33,30
- p=11: max M2=45, equality histograms=22, observed M0..M4=55,50,45,42,39

Three transferred roots: [figurate stagger / Pisot slope ladder](https://github.com/eliottcassidy2000/math/commit/f6431c01292591f8bb6beb818ba9c9fbf587208e) provides the historical 1-vs-3 staircase family, here collapsed by stricter adjoining constraints; [Chan-Pak period-three precision phase](https://github.com/eliottcassidy2000/math/commit/9cf8f18fefb721d2a5b63c35e61ad309c3dfa60d) motivates separating phase classes rather than averaging; [Hardy's exact odd switch-rank histogram](https://github.com/eliottcassidy2000/math/commit/4c3d5cf8764f56cc5f377d1d9e8950253a08ca46) distinguishes invariant quotient from physical named lifts. Our three-clock is exact but not an equivalence with the other clocks. No general arbitrary mixed-margin theorem yet.
