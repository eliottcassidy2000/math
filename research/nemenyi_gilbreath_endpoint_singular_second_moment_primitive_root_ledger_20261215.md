# Endpoint singular weights have an exact pair-correlation product

The [short-progression mean theorem](https://github.com/eliottcassidy2000/math/blob/dacd425ceb0147c38189dca0d92ee04fb63efd06/research/gilbreath_singular_endpoint_mean_growing_logarithmic_sites.md) averages the change in singular series upon adding one endpoint to a fixed admissible block. Its second moment has a stronger arithmetic signal: on the undilated Gilbreath tent, all possible unbounded growth is exactly the reciprocal-prime product for which 3/2 generates the nonzero residues.

Let F be an admissible set of k≤A log H integer offsets, and x_t=a+Lt a progression of H points. Compare the endpoint weights S(F∪{x_t})/S(F) and S(F∪{x_t+b})/S(F), for a fixed displacement b (allowed to depend on H). Assume all nonzero differences from F in either progression are bounded by H^A. Omit collisions with F in either rail; still divide by H. Let A_p=F mod p, ν_p=|A_p| and i_p(b)=|A_p∩(A_p−b)|. On unpinned primes the local product factor is exactly
    
    C_p(b) = 1 + [p i_p(b)−ν_p²]/[(p−1)²(p−ν_p)²].

The short-progression mean of the pair product is
    
    (Π_(p|L) R_p(a)R_p(a+b)) · (Π_(p∤L) C_p(b))
           · [1+O_A((k+1)/(log H log log H))].

Here R_p is the one-endpoint multiplier. If a pinned factor is zero or an unpinned C_p vanishes, the entire pair product vanishes on every endpoint of the progression.

## Local proof

On an unpinned p-cycle write
    
    R_p(x)−1 = p(1_(x∈A_p)−ν_p/p)/[(p−1)(p−ν_p)].

Its mean is zero. Multiply two such forms and use joint occupation probability i_p(b)/p. This gives the displayed C_p(b). In particular
    
    C_p(0)=1+ν_p/[(p−1)²(p−ν_p)].

Every C_p(b) is at least 1−1/(p−1)² for p≥3: use i_p≥max(0,2ν_p−p). Thus the truncated product is bounded below by an absolute positive constant unless its p=2 factor vanishes. Also |C_p(b)−1|≤C_p(0)−1 by the local Cauchy–Schwarz inequality, and C_p(0)−1≤2ν_p/[p(p−1)]. These observations control the infinite tail even when a fixed block occupies all but one residue.

## From one residue cycle to these short progressions

Use the same cutoff y=c log H and CRT period W≤H^(1/4) as in the mean theorem, after removing the pinned factors. The product A(t) of pair factors over unpinned primes up to y is nonnegative, W-periodic, and has the truncated product as its mean over W. Replacing the finite progression by this average costs relative O(W/H); removing at most 2k collision points costs O(kW²/H), since A(t)≤W².

The pointwise positive tail product is bounded absolutely just as for the first moment: use the two products of nonzero differences from F, and at a hit use R_p≤p/(p−1). The telescoping bound for the pair tail follows from |R_p(x)R_p(x+b)−1|≤2|R_p(x)−1|+|R_p(x+b)−1|. On each fixed W-class, each unpinned residue occurs H/(Wp)+O(1) times. The full mean of |R_p−1| is 2ν_p/[p(p−1)] on either rail, so the weighted tail through √H costs relative O(k/(y log y)+kW log H/H). Beyond √H, the nonhit errors sum O(k/√H), and the two products of differences bound the number of hit primes by O_A(k), with errors O_A(k/√H). Appending the infinite tail of the product of C_p changes the relative result by at most O(k/(y log y)). This proves the pair formula using the same assumptions as the first moment.

## The undilated endpoint tent and primitive roots

Take the [undilated endpoint tent](https://github.com/eliottcassidy2000/math/blob/ff0a831ada197abd1040d5408a29dfa182b1abb4/research/gilbreath_sharp_endpoint_tent_undilated_prime_admissible_near_ties.md) at scale 2 and depth h, with either one of its fixed near-tie progressions. Let k=h+1. Only 2 is pinned, with endpoint multiplier 2. At 3 the fixed block has two classes, giving C_3(0)=3/2. For primes p≥5 its occupancy is min(k,ord_p(3/2)). When p≤k+1, this is the full order. For p>k+1 the total of the variance contributions is O(log(k+2)/k), by bounding ν≤k and summing k/[(p−1)²(p−k)] even over all integer p>k+1.

For p≤k+1 with 3/2 primitive, C_p(0)=p/(p−1). At the other primes, the order is at most (p−1)/2, and C_p(0)−1≤1/(p−1)². Consequently the second moment divided by the square of the first moment is

    C_* · Π_(5≤p≤h+2 : ord_p(3/2)=p−1) p/(p−1)
        · [1+O(1/log(h+2))],

where C_* is 3/2 times the convergent product of the nonprimitive factors using their full orders. This ratio is bounded in h **if and only if** the reciprocal sum of the primitive-root primes for 3/2 converges. No assertion that this sum does or does not converge is needed for the exact reduction. It is an arithmetic fluctuation effect on weights; it supplies no law for actual prime occurrences or for the fixed wall starting at 2.
