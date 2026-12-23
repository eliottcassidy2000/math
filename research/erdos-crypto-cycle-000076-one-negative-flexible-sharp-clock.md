# Sharp one-negative flexible margin threshold, all moduli

Cycle 143/223; 000076 opening title only, independent finite combinatorics. Extend the [narrow-margin mixed problem](https://github.com/eliottcassidy2000/math/commit/b296878a4e674f4791f023d282ba0137671943bd). For u=p+1, one residue-one column and z residue-zero columns, all compatible row residues are realizable iff
    z >= B-floor(p/2), B=p(p-1)/2.
Consequently the sharp total length for this column family is B-floor(p/2)+1, rather than B. Complement gives the reverse sign. This holds for all integer p>=3, not just primes.

## Signed clock proof
The zero-residue column is either empty or g_i=1-e_i, the all-but-i column. The one-residue column is 1 or 1-g_i. Subtract its baseline 1. The map x -> sum_i x_i g_i over Z/p has kernel exactly the constant vectors and image the zero-sum vectors: it equals (sum x)1-x, so this follows directly even at composite p. Thus each compatible named target has a coefficient list of residues unique up to common rotation t. Write S_t=sum_i[x_i+t]_p and n_t=number of coefficients equal to p-1 at t. Then S_(t+1)=S_t+p+1-p n_t, and the average S_t equals (p+1)(p-1)/2. One allowed negative unit reduces the positive budget from S_t to S_t-p+1 iff n_t>0. Therefore the minimal required z is
    M=min(min_t S_t, min_(t:n_t>0)(S_t-p+1)).
Indeed an actual negative choice with no residue p-1 does not reduce the nonnegative representative sum (it can only cancel a positive copy).

Since S_(t+1)=S_t+1 mod p, the p states have distinct residues. Index them by r=0,...,p-1 so S_t=M+r+p k_r with k_r nonnegative integers. If r<p-1 and k_r=0, then n_t=0 by the definition of M, so k_(r+1)=1. Among each disjoint adjacent pair (0,1),(2,3),..., at least one k is positive. Thus sum k>=floor(p/2). But summing S gives pM+B+p sum k=(p+1)B, exactly M=B-sum k. The bound follows.

Sharpness and full equality classification: every extremal has sum k=floor(p/2), hence binary k with that many ones, with no consecutive zero in the *linear* path 0,...,p-1, not a cycle. For odd p=2m+1 this is the unique alternating word starting and ending at zero; for even p=2m it is any of m+1 words obtained by selecting m of m+1 gaps around m ones for a single zero each. Conversely each such sequence gives nonnegative n_r=1+k_r-k_(r+1) for r<p-1, and n_last=2+k_last-k_0. These sum to p+1. Interpret n_r as the counts of coefficients wrapping at that phase, obtaining a residue histogram. Its actual S clock is the prescribed clock because increments agree and the required mean agrees. Each phase obeys S>=M and every occupied wrap satisfies S>=M+p-1, so its minimal budget is at least the bound, hence equal. Thus exactly p extremal coefficient histograms for odd p and p(p/2+1) for even p, counting common cyclic translates (not target orbits). This count is for pooled coefficient histograms, not labeled binary matrices.

## Replay
Exhaustive all weak compositions of p+1 into p coefficients through modulus 11, computing M by p successive exact S updates.
- p=3: B=3, sharp z=2, extremal histograms=3.
- p=4: B=6, sharp z=4, extremal histograms=12.
- p=5: B=10, sharp z=8, extremal histograms=5.
- p=6: B=15, sharp z=12, extremal histograms=24.
- p=7: B=21, sharp z=18, extremal histograms=7.
- p=8: B=28, sharp z=24, extremal histograms=40.
- p=9: B=36, sharp z=32, extremal histograms=9.
- p=10: B=45, sharp z=40, extremal histograms=60.
- p=11: B=55, sharp z=50, extremal histograms=11.

Archive roots: [signed row omissions on rational ellipse rails](https://github.com/eliottcassidy2000/math/commit/4b3cb6cbf3e40935adc8a59de29d560668e7017d) keep sign-sensitive deletions instead of unsigned volume; [wheel-105 potential](https://github.com/eliottcassidy2000/math/commit/f23593f60b0564db9bcf566b0e2a0c846c7f27b5) extracts exact equality from a summed clock; [metagraph closed/open tilings and independent shore](https://github.com/eliottcassidy2000/math/commit/466113f5c067dd92b2cf2ece5a3122b461917c55) suggests an independent-set register, here a literal path of forbidden consecutive zeroes. Hardy/Riemann's arbitrary flexible mixture theorem at B is strictly strengthened for one negative. The remaining arbitrary fixed-middle/mixed-flexible families are not claimed.
