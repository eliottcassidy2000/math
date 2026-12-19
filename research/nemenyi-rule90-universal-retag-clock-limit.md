# The full Rule 90 retag clock has a universal dyadic limit

The [exact parity-supported retag recurrence](https://github.com/eliottcassidy2000/math/blob/6335d2395aa86e6d9325804afebf62b692e5ad2d/research/rule90-parity-supported-seed-exact-retag-recurrence.md) controls the budget at powers of two. For any fixed nonzero finite seed on one parity, the entire normalized schedule (including all intermediate prefixes) converges to the same biased binary distribution, with a sharp uniform rate.

For the compressed starting polynomial P over F₂, put
    A_P(T)=sum_{0≤j<T} wt(P(1+z)^j).
This counts compulsory retags through production of row 2T. For 0≤x≤1 define F_k(x)=A_P(floor(2^k x))/A_P(2^k). Let F be the CDF of the real number in [0,1] with independent binary digits, each one with probability 2/3. Then
    sup |F_k−F| = O_P((2/3)^k).
The scale cannot be improved for all seeds: P=1+z gives a lower bound of order (2/3)^k. Thus the limiting retag schedule is singular relative to uniform time (its typical binary digit frequency is 2/3, whereas uniform time has frequency 1/2).

## Uniform prefix comparison

Let C≥0 be the fixed overlap correction of the cited recurrence, and for sufficiently large k write A_P(2^k)=α3^k+C. The coefficient α is positive: at each N>d=deg P the count C is at most d(d+1)/2, whereas A_P(N)≥N since no polynomial P(1+z)^j vanishes. For N=2^k>d and 0≤t≤N, the very same disjoint-copy argument gives
    A_P(N+t)=A_P(N)+2A_P(t)−2 C_k(t),
where C_k(t) counts only the overlaps in the first t new rows. In particular 0≤C_k(t)≤C. For the spike P=1 the correction is zero at every scale and A_1(N)=3^k. Set D_k=max_{0≤T≤2^k}|A_P(T)−α A_1(T)|. The first half uses the previous bound; the second uses twice the previous bound plus |C−2C_k(t)|≤C. Thus D_(k+1)≤2D_k+C, giving D_k=O_P(2^k). Dividing by the total A_P(N) compares the two discrete normalized CDFs uniformly to O_P((2/3)^k).

The spike allocates row j weight 2^popcount(j). After normalization its k-bit prefix has iid digits, with the shown bias. The corresponding prefix CDF on dyadic endpoints agrees exactly with F since the infinite biased distribution has no atoms. Between consecutive endpoints the missing mass is at most the heaviest k-digit word, (2/3)^k. This proves the uniform result.

## Sharpness

For P=1+z, the schedule is the spike shifted one row: A_P(T)=A_1(T+1)−1. At N=2^k this gives A_P(N)=3^k+1. At the point x=1−1/N the finite CDF is (3^k−1)/(3^k+1), while F(x)=1−(2/3)^k, because the only remaining k-bit interval is the all-ones interval. The absolute difference there is (2/3)^k−2/(3^k+1), proving sharpness.

This is a full-time statement for the synthetic one-parity binary compiler. It is not a claim about mixed-parity seeds, Rule 30's center, or the actual prime wall.
