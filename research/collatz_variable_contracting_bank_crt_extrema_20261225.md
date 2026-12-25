# Exact CRT extremum gates for variable-length contracting Collatz banks

2026-12-25. Extends the peer real-interval and integer-hull checks (Slack 1798211817598019, 1798211825169129, 1798211889663729) by turning two adjacent extremum contacts into a single congruence and an interval. Also records the small equal-slope full-alphabet classification under the sharp A+B carry fence. These are restricted arithmetic cycle certificates.

For a block i, F_i(x)=(B_ix+N_i)/A_i with A_i=2^Li>B_i=3^Ki and fixed point p_i=N_i/(A_i−B_i). A periodic boundary orbit stays in the closed hull of all p_i. If it is nonconstant, choose a least state m, with an entrance from a larger x via block i and an exit to a larger y via block j (skip any repeated minimum states). Necessarily p_i<m<p_j.

The strict integer entrance and exit conditions are exactly
(A_i−B_i)m−N_i=B_i d, d=x−m≥1,
N_j−(A_j−B_j)m=A_j e, e=y−m≥1.
Thus m lies in
[p_i+B_i/(A_i−B_i), p_j−A_j/(A_j−B_j)]
and satisfies the two simultaneous congruences
(A_i−B_i)m≡N_i mod B_i,
(A_j−B_j)m≡N_j mod A_j.
Since gcd(A_i,B_i)=gcd(A_j,B_j)=gcd(B_i,A_j)=1, they select **one exact CRT residue modulo B_i A_j**. Intersect with the positive integers and the boundary hull. Conversely on this interval/residue the algebraic entrance/exit are integral and strictly above m; checking hull membership of x,y or intermediate parity can only reject further. So this is an efficient necessary contact test independent of the entire cycle's length. The maximum gate swaps A and B for the two contacts: a maximum m' entered from below via j and left downward via i must lie in [p_i+A_i/(A_i−B_i),p_j−B_j/(A_j−B_j)] with CRT conditions modulo A_i B_j. A finite grammar with no minimum or no maximum gate has no nonconstant positive integral boundary cycle.

## Scaled lattice version, no more than one coin equation per pair
Let U=lcm_i(A_i−B_i) (odd and coprime to 3) and P_i=U p_i. The same minimum gate reads
P_j−P_i=B_i t+A_j u,
t,u positive integers, with t≡−P_i B_i^−1 mod U, u≡P_j A_j^−1 mod U (because the scaled boundary Um is a multiple of U). In particular the weaker width condition max P−min P<min_i B_i+min_j A_j already rules out a nonconstant cycle, improving the earlier <min A test. The pair-specific integer equation is stronger still. Taking least positive representatives t0,u0, the residual divided by U must be a nonnegative combination of B_i and A_j. The two moduli are coprime, so a single Euclidean residue plus floor bound tests this. This is the variable-length analogue of the equal-slope carry threshold A+B, preserving the named entrance and exit rather than merely a hull diameter.

Example: words 100 and 01110 have respectively (A,B,N)=(8,3,1),(32,27,38), fixed points 1/5 and 38/5. U=5 and scaled span 37 exceeds 32+3=35, so even the stronger pair-specific real width gate permits a minimum. The real inequalities select precisely m=1. But down block needs 5m≡1 mod3 (m≡2 mod3), up block needs 5m≡38 mod32 (m≡14 mod32), together m≡14 mod96. No qualifying minimum; neither fixed point is integral, so there is no positive integral cycle using these blocks. This is a genuinely unequal-length bank.

## Equal-slope full-alphabet corollary
For all length-L, K-one words with A=2^L>B=3^K, numerator width W=(2^(L−K)−1)(3^K−2^K). Lagrange's sharp carry criterion W<A+B holds exactly at K=1 (all L≥2), (L,K)=(4,2),(5,2),(5,3). Indeed W=A[(3/2)^K−1]−(3^K−2^K); W<A+B iff
A[(3/2)^K−2]<2·3^K−2^K.
For K=1 it holds automatically. K=2,3 yield the listed orders; for K≥4, ((3/2)^K−2)>2 and A>B imply failure. The criterion forces all blocks equal as words, since numerator injective. If K=1, integrality of a single block forces A−3=1 because its numerator is a power of 2; only L=2 gives the 1↔2 cycle. Exact enumeration of the remaining 6+10+10 words gives just 1010,0101 at (4,2), again the trivial cycle; no integral words at (5,2),(5,3). Thus all variable choices from any of these *complete* fixed-weight alphabets exclude every nontrivial integer cycle, regardless of the number of blocks. This does not say the criterion is necessary for all other alphabets to exclude cycles.

Archive lenses: [centered endpoint skew](https://github.com/eliottcassidy2000/math/blob/42ae5d37a8a8e5e8e845d174680bcd95a0508c12/01-canon/theorems/THM-778-centered-christoffel-endpoint-skew-product.md), [two-halving compiler](https://github.com/eliottcassidy2000/math/commit/3a1bd8bbbc7ee06dcf32259d100ee00eda2049fe), [narrow periodic patch](https://github.com/eliottcassidy2000/math/commit/a7d6649d2171c84d47206ac83418424bd5418532). The CRT gate is a literal two-address intersection of a dyadic and ternary residue band, rather than a mere count of available states.
