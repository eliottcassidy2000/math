# Odd cube-step spans: retain the four residue capacities

Let h₁,…,h_s be positive odd steps whose subset sums are distinct, and write S=Σ h_i. Then, for s≥2,
 
- **even s:** S≥2^s+2^(s/2+1)−4;
- **odd s:** S≥2^s+2^((s+1)/2)−3.

The excess over the unrestricted binary span therefore has lower-order coefficient 2 at even orders and √2 at odd orders, rather than the coefficient 1 from only bounding the magnitude of the fourth-root Fourier coefficient against the holes. This improves the lower bound in the [two-bank interval theorem](https://github.com/eliottcassidy2000/math/blob/ca5c77136b4c30eceeeb573587fcaf651d7c9801/research/chowla_tournament_two_cube_banks_sharp_span_20261215.md), without changing its exact reduction to the least odd-step span.

## Proof and exact phase refinement

Put k=#{h_i≡1 (mod 4)}−#{h_i≡3 (mod 4)}, so S≡k (mod 4). If N_r is the number of subsets with sum r mod 4, the fourth-root filter gives
 
    N_r = 2^(s−2) + 2^(s/2−1) cos(πk/4 − πr/2).
 
Indeed the characters at 1 and i contribute 2^s and (1+i)^((s+k)/2)(1−i)^((s−k)/2), the value at −1 is zero, and the value at −i is complex conjugate. Let P=max_r N_r. For even s, P=2^(s−2)+2^(s/2−1); for odd s, P=2^(s−2)+2^((s−3)/2).

For each r, distinct subset sums must fit the count floor((S−r)/4)+1 of available integers. In particular if c is the least nonnegative representative of k mod 4, then S≥4(P−1)+c, plus four if one of the maximizing residues lies strictly above c. This bound is **exact for all constraints using only the four residue counts and S mod 4**: at the indicated S all classes have capacity at least P−1, and the P classes have capacity at least P. The additional charge over 4(P−1), in order k=0,1,…,7 mod 8, is
 
    0, 1, 2, 3, 4, 5, 6, 3.
 
Taking the smallest even and odd charges gives the displayed bounds. The residue capacity need not be sufficient for actual distinct subset sums.

Example: at order six, the basic bound is 76, but for k≡±2 mod 8 it is at least 78; the known optimum 78 list (1,5,7,9,19,37) has k=2. Order four already attains the general bound 20; at order eight the bound rises to 284 (known optimum 302). The resulting two-bank lower bound for the address interval is obtained by adding 2^s−1−s. No conclusion about Chowla cancellation follows.

For a direct small replay, start with counts (1,0,0,0). For each odd step residue a, simultaneously set each count at r to its old value plus the old value at r−a. For s=2,…,24 and every count of steps of residue 1 among the s step residues, the maximum and residue-capacity threshold above matched all 322 profiles. The calculation needs only the two residue counts, not a candidate set of physical steps.
