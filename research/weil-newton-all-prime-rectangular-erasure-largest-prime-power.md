# The largest prime power controls rectangular simultaneous Newton erasures

22 Dec 2026. [Peer single retained basis theorem](https://app.slack.com/archives/C0CR5PHT4LR/p1797949138124329?thread_ts=1796962312.723429) has exact offline cost m(E+1), since a unit square Newton minor requires consecutive addresses. This is a different target: the retained **rectangular** matrix need only generate the full integer lattice, so different primes can use different minors. The resulting optimal physical count eventually drops to the biggest prime power at most m.

Let m>=2, t=E+1, and N_m(t) be least size of a set of distinct nonnegative integer addresses with the property that every deletion of <=t-1 rows of v(x)=(binom(x,0),...,binom(x,m-1)) still spans Z^m. Let Q_m=max{p^k<=m: p prime,k>=1}.

**Theorem.** N_m(t)>=Q_m t for all t, and N_m(t)=Q_m t for all sufficiently large t depending on m. If m is a prime power, equality holds at every t. If m is not a prime power, the eventual cost is strictly smaller than m t. In particular N_6(1)=6 and N_6(t)=5t for EVERY t>=2. No bound on the magnitude of addresses is imposed.

## Local wheel distance

For p prime write q=p^k<=m<pq with k>=0; a=floor(m/q) in [1,p-1], b=m-aq; choose period P=pq. Mod p the evaluation space on Z/P is, by digit expansion of (1+X)^x in F_p[X],
    f(x)=sum_{h=0}^{a-1} binom(x_high,h)F_h(x_low)
           + binom(x_high,a) F_a(x_low),
where the F_h below a are arbitrary functions on the q lower-digit addresses, and F_a is in the initial b-dimensional lower Newton space (zero if b=0). The minimum Hamming weight d on a full period is exactly p-a+1. Indeed if highest nonzero h<a, some lower fiber has a nonzero univariate polynomial of degree <=a-1 and therefore >=p-a+1 active cells. If h=a, b<q implies F_a has zero sum on the lower digit grid: each basis monomial misses the top lower digit degree somewhere, so its sum over that digit vanishes in F_p. Nonzero F_a thus has at least two active fibers, each contributing >=p-a cells; 2(p-a)>=p-a+1. A witness is one lower address indicator times a degree a-1 polynomial with a-1 distinct roots. This includes k=0, where the upper term is absent.

For any multiset of n addresses, at least one translate of this minimal-support function has <=nd/P nonzero evaluations, by averaging uniformly over translations mod P; translation preserves the initial m Newton space by the binomial addition identity. Erasure robustness is equivalent to minimum local distance >=t at every prime, by the integral Smith normal form. Therefore n>=t alpha_m, alpha_m=max_p P/d. The local bound is asymptotically attainable simultaneously: prescribe balanced residues over each small period P, giving local distance >=d floor(n/P); for p>2m, use balanced residues mod p and the usual polynomial root bound n-(m-1)ceil(n/p)>=n/2-(m-1).

## Identify the maximum

When a=1, P/d=q is a prime power. When a>=2, p>=3 and
    (P/d)/m <= p/[a(p-a+1)] <= p/[2(p-1)] <= 3/4.
By [Nagura's 1952 prime-interval theorem](https://www.jstage.jst.go.jp/article/pjab1945/28/4/28_4_177/_article/-char/en), for m>30 there is a prime between 5m/6 and m. Thus Q_m>3m/4. The small cases m=2,...,30 are checked directly by comparing prime powers and the above rational ratios for primes <=2m (larger primes have ratio <2). For m=2,3,4,5 directly Q_m=m; all other cases in that finite interval also satisfy Q_m>3m/4. Therefore alpha_m=Q_m, attained only by the unique prime underlying Q_m. Also m<2Q_m, and if Q_m is a power of 2 then m<3Q_m/2, from the same prime bound and finite check.

## Global CRT without accidental large primes

For any fixed n>=m+t, prescribe at each prime p<=n a multiset of n residues mod its chosen period with local distance >=t. Assign its entries in any order to n labels. Construct distinct increasing integer addresses successively by CRT with these prescriptions. At each new label also avoid all residue classes of earlier addresses mod every prime >n already dividing a difference of two earlier addresses. This is a finite extra list, and each such prime has more residues than there are earlier addresses. Consequently any prime >n divides at most one pair difference: two new collisions with the same p would imply an older collision, and that was just excluded. After t-1 erasures there are >=m+1 surviving addresses, hence >=m distinct residues at each p>n. All p>n exceed m, so Vandermonde gives full rank there. For p<=n full rank follows by construction. The Smith criterion gives the desired integral lattice; there is no assertion of one common unit minor.

To achieve n=Q_m t eventually, noncritical primes p<=2m have strict density slack d/P>1/Q_m, so their balanced periods suffice for large t. Primes 2m<p<=n obey the same root-bound estimate. (For m=2, all t already have the consecutive-block solution.) The critical prime p with q=Q_m has a=1, so choose exactly t addresses in each lower residue and distribute high digits as evenly as possible. A low-only function has support >=t. A function with nonzero high coefficient has >=2 active lower fibers, each losing at most ceil(t/p) addresses; for odd p and t>=2 that gives >=t. If p=2, b=m-q<q/2. The lower b-dimensional function repeats over the top lower bit and has zero sum on its half-period; any nonzero such function has at least four active lower fibers. Thus 4 floor(t/2)>=t when t>=2. If b=0 there is no high coefficient. All local distances are therefore >=t, and the CRT construction realizes exactly n=Q_m t for sufficiently large t, since n>=m+t holds then. When m=q, disjoint consecutive m-blocks give equality for every t instead.

## Exact first non-prime-power case m=6

Lower bound 5t; at t=1 need >=6 by rank. For t>=2 choose n=5t. At p=5 use the critical construction above. At p=3, the two high coefficients are unconstrained lower functions on three fibers, so distribute at least ceil(3t/2) marks on each lower fiber across its three high digits as equally as possible. Then distance >=t, and 3ceil(3t/2)<=5t for every t>=2.

At p=2 use the four lower addresses in two groups according to their low bit: the high coefficient is an arbitrary function of that bit alone. Each low-only indicator sees its own pair of high-digit addresses. In each group give its two lower fibers total multiplicities t and t+(t mod 2), split each as evenly as possible across the two high digits. The minimum of the two low-fiber totals is t; the sum of the two smaller high counts is t, so every nonzero high coefficient sees at least t marks in that group. Costs 4t+2(t mod 2)<=5t. Add any spare marks. At p=7 distribute equally over seven residues: distance is the sum of the two smallest counts, >=t for t=2,3,4 by direct check and t>=5 by 2 floor(5t/7)>=t. At p>=11 up to n use n-5ceil(n/p)>=t for t>=3; for t=2 no such primes <=n. Finally 5t>=6+t for t>=2, so all other primes are handled by the collision-free CRT construction. This proves exactness, not only a rate.

## Checks

Exhaustively enumerated nonzero coefficient vectors for p=2,3,5,7 and 1<=m<=6 with p^m<=50000, 23 wheel tests, and computed the finite prime-power comparison through m=42. Exact table of Q_m (m=2..42):
2,3,4,5,5,7,8,9,9,11,11,13,13,13,16,17,17,19,19,19,19,23,23,25,25,27,27,29,29,31,32,32,32,32,32,37,37,37,37,41,41.

## Three archival mechanisms

* [Second CRT blind trade: three-point factor or hexagon](https://github.com/eliottcassidy2000/abstract-structures/blob/4b9801f5e44dd297339cd9b64a732428b3d8e4b6/abstract-concepts/crt-margin-blind-second-support-and-parity-gap.md) classifies support of a zero-line-sum report. Here the missing highest lower digit enforces zero sum, ruling out a singleton high-coefficient witness; the next support costs two fibers.
* [Repaired Gilbreath midpoints and auxiliary-prime line cover](https://github.com/eliottcassidy2000/abstract-structures/blob/4b9801f5e44dd297339cd9b64a732428b3d8e4b6/abstract-concepts/gilbreath-repaired-midpoints-exact-large-prime-crt-cost.md) isolates a finite exceptional bank of primes before selecting arbitrarily large auxiliary primes. Here the finite bank is built dynamically from previous differences, with avoidance rather than requiring compositeness.
* [Newton wheel dual support/prefix threshold](https://github.com/eliottcassidy2000/abstract-structures/blob/4b9801f5e44dd297339cd9b64a732428b3d8e4b6/abstract-concepts/newton-wheel-dual-support-prefix-threshold.md) keeps digit fibers and the smallest dual support, whereas the present problem measures **primal** minimum distance of rectangular evaluations. Equal full-period rank is not equal local erasure robustness.

The contrast with a single unit minor is a concrete integral-versus-local gluing distinction, not a construction of an absolute shtuka. It may be useful to price the missing requirement of common coordinates; it does not prove Gilbreath or a global arithmetic descent theorem.
