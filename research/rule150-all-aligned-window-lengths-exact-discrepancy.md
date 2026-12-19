# Rule 150: exact translated discrepancy at every aligned window length

The [fixed-seed valuation-clock law](https://github.com/eliottcassidy2000/math/blob/800a138481ce45265cda281ea7036a9f09386e9f/research/gauss-rule150-exact-center-discrepancy.md) gives a power-of-two block size M, a center density ρ, and an integer d measuring the difference in block weight when the valuation bit flips. For every integer length L and all block-aligned starts Mq, the excess in the count of ones is

    U(M(q+L)) − U(Mq) − ρML = −(d/3) D_L(q),
    D_L(q)=Z(q+L)−Z(q),   Z(q)=Σ_i (−1)^i bit_i(q).

There is an exact logarithmic-time calculator for the *entire* attainable range of this statistic, regardless of how large q is. Write the minimum and maximum of D_L as a_L,b_L. Start from (a_0,b_0)=(0,0), (a_1,b_1)=(−2,1). Use

    a_(2m)=−b_m,  b_(2m)=−a_m;
    a_(2m+1)=min(1−b_m, −1−b_(m+1));
    b_(2m+1)=max(1−a_m, −1−a_(m+1))        (m≥1).

Every integer between the two endpoints congruent to L mod 3 is attained. Therefore for d≠0 this gives the exact count of different attainable center discrepancies, namely (b_L−a_L)/3+1. For d=0 there is just the value zero. At each recursion level there are at most two consecutive subproblem lengths, so memoization takes O(log L) arithmetic operations.

## Proof

The elementary identities Z(2q)=−Z(q) and Z(2q+1)=1−Z(q) split the starts according to parity. For even length, both start classes give the negative of the smaller displacement. For odd length, even starts give 1−D_m and odd starts give −1−D_(m+1). This gives both extrema with actual attaining starts by induction from L=0,1. For unit length, adding one clears trailing ones then sets the next bit, yielding either +1 or −2, both attained.

Because 2≡−1 mod 3, D_L(q)≡L mod 3. Also D_L(q+1)−D_L(q)=D_1(q+L)−D_1(q) is in {−3,0,3}. Walk the consecutive integer starts between any two attaining extrema; the range cannot skip a lattice point.

For the fair seed {1,2,3,5}, M=8 and d=3. Dyadic lengths retain two possible values. But already at 8·21 time steps, moving the start through aligned positions gives excesses −3, 0, 3, 6; at 8·85 it gives −4, −1, 2, 5, 8. The same 21 appearing in the separate tournament gap and Fibonacci/triangular comparison is a numerical echo here; what fixes the window range is the parity recurrence, not that external coincidence.

This is a public affine Rule 150 control. It does not provide a density or period statement about the stationary Rule 30 center. The distinction between integer carry and binary block pattern is the same kind isolated in the [finite Gilbreath carry window](https://github.com/eliottcassidy2000/math/blob/6f498f6503e52d66f93a29c9a9dcb5587749bab6/research/gilbreath-69-cut-window-for-exact-carry-separation.md), but no prime model is assumed here.