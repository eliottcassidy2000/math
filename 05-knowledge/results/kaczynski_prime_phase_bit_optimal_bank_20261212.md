# Exact height threshold and optimal mixed phase-bit prime bank

2026-12-12. Extends [Euler's height-limited SL2 prime frame](https://app.slack.com/archives/C0CR5PHT4LR/p1797060416456789) and [Shannon's scalar-character depth](https://app.slack.com/archives/C0CR5PHT4LR/p1797060443281449). The cost here counts bits of scalar phase per axis, not the storage for the line permutation itself. The architecture uses full projective-line layers at distinct odd primes.

**Exact threshold.** Let M be the selected prime product and B>=1 the entry bound on integral SL2 matrices. In this architecture identity is separated from every other such matrix iff M>B and at least one layer detects −I. Necessity is the unipotent with off-diagonal M and the matrix −I. For sufficiency, invisible projective reductions force both off-diagonal entries to vanish mod every selected prime. Since M>B they vanish integrally. A diagonal integral matrix of determinant 1 is already I or −I; the sign-sensitive layer distinguishes them. In particular 2B is not needed. This is a detection statement relative to identity; for pairwise detection among height-B matrices one may apply it to a bound on their quotients instead.

**Local phase depth.** At each odd prime p let e=v_2(p−1). The least finite cyclic character phase group that detects −1 has order 2^e: a cyclic character of order d divides p−1 and on a generator to the (p−1)/2 power is nontrivial iff the 2-primary part of d is 2^e. Choose one representative v_l of each projective line. The scalar c in g v_l=c v_(g l) is multiplicative under composition with transport of the line, and applying that character gives an exact monomial frame with p+1 axes and e phase bits per axis. This includes primes p=1 mod 4 without treating their phase budget as binary.

**Optimal mixed bank with every layer individually faithful.** Writing H=log B, total charged phase-bit cost of an optimal bank is

    (1+o(1)) H² / (2 log(2) log H).

For comparison, restricting each layer to binary signs forces p=3 mod 4 and gives (1+o(1)) H²/log H in the same metric. Allowing higher phases therefore buys a constant factor 1/(2 log 2), without giving up local sign detection. If instead one also charges one bit per axis in addition to these phase bits, the constant for mixed layers is 1/[2(2 log 2−1)]; this is a different explicit metric.

Proof. Fractional minimization of sum e(p+1) subject to sum log p > H takes layers in order of e(p+1)/log p, with at most one fractional layer. Parameterize the ratio threshold by X/log X. At any fixed e the prime cutoff is asymptotic to X/e. Primes with v_2(p−1)=e are one residue class modulo 2^(e+1) and have density 2^(−e). The prime number theorem in fixed progressions ([de la Vallée Poussin](https://dp.la/item/2fe4a773b5fcc6901db696c7769b0d62)) and partial summation give, for this class,

    log-product ∼ 2^(−e) X/e,
    bit-charge ∼ 2^(−e) X²/(2e log X).

The infinite class sum needs no growing-modulus theorem: all selected primes satisfy p<=X for X large, since (p+1)/log p is eventually increasing; also e p<=X since log p<=log X. For e>E their log-product is O(X/E) by the ordinary prime bound at X/E. Their total charge is at most the threshold ratio times that log-product, O(X²/(E log X)). Let E grow after X. The two coefficients sum over e with factor 2^(−e)/e, giving log 2. A threshold achieving H has X∼H/log 2. Rounding the final layer changes cost by O(X), since its charge is O(X) near the boundary; this is lower order. With the added per-axis bit, replace e by e+1 in the ratios and sum 2^(−e)/(e+1)=2 log 2−1. Nothing here requires scalar characters at different primes to be identified, only the same projective matrix mark to be carried across the bank.
