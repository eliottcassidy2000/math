# A linear lower bound on the worst Syracuse guard-digit budget

The [finite carry and alias work](https://github.com/eliottcassidy2000/math/commit/68bb3ee6cbbf0205b5eb485821e38933229b5a2f) counts fixed-delay collisions. There is a complementary obstruction valid at every delay budget, even when average Fourier energy is diagonal-dominated at large widths.

Let G(d) be the least nonnegative extra digit count such that for every k, reducing the normalized rational address modulo 3^(k+G(d)) identifies every word with exactly d extra delays. Its alphabet has size M(k,d)=binom(k+d−1,d). Since a conductor of length k+g has only 3^(k+g) residues,

    G(d) >= max(0, ceil(log_3(max_k M(k,d)/3^k))).

The exact optimizing width is k=ceil(d/2) (also k=d/2+1 when d is even), because the successive ratio of M(k,d)/3^k is (k+d)/(3k). At that width Stirling's formula gives

    max_k M(k,d)/3^k  ~  (3/2)^d / sqrt(6 pi d).

Indeed at d=2h the maximum equals (1/3)binom(3h,2h)/3^h; the adjacent rounded value at odd d has the same asymptotic constant. Thus the worst guard is at least log_3(3/2)d−(1/2)log_3 d−O(1). Moreover, for any fixed a<log_3(3/2), at width ceil(d/2) and guard floor(ad), one residue has exponentially many histories. This is not just an exceptional pair.

A complementary two-ended decoder gives the elementary upper bound. Multiply the rational address by 2^(k−1) to make an integer N. The last occupied position of the original address is recovered by its negative 2-adic valuation: the last cluster has odd coefficient while all earlier clusters have smaller powers of two in the denominator. Subtract the last unit term, divide by two, and repeat. Hence different words give different N. All lie between 2^(k−1)(2^d−1) and 3^(k−1)(2^d−1). Therefore reduction modulo 3^(k+g) separates them whenever 3^(g+1)>=2^d−1, giving

    G(d) <= max(0, ceil(log_3(2^d−1)) − 1).

Neither side assumes words are randomly selected. A collision at a shorter width remains one at any longer width after padding initial empty positions, which multiplies the rational address difference by a power of t=3/2. Thus the entropy obstruction cannot be removed by requiring a large minimum conductor. This complements average mixing estimates, which do not bound worst-case injectivity.
