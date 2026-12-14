# A first-center Hart probe changes regime at the cubic factor scale

For an odd semiprime n=qr∈[X,2X] with distinct primes q<r, let M(n) be the least positive integer k for which the first-center test a=ceil(sqrt(kn)) yields a square a²−kn=b² and a proper gcd with n. Fix a real alpha in (0,1/2); restrict q to [X^alpha,2X^alpha] and keep q<r.

- For alpha<1/3, for every sufficiently large n in the shell, M(n) is the least positive odd integer u satisfying
  ```
  uq > r + 2 − 2 sqrt(2r).
  ```
  In particular M(n) ~ r/q. This is an exact first-center threshold, not merely a guaranteed choice.
- For alpha=1/3, M(n) is bounded above and below by constant multiples of X^(1/3), for every sufficiently large n in the shell.
- For 1/3<alpha<1/2, M(n)=X^(1/3+o(1)) in the density-one sense: for every fixed epsilon>0 a proportion tending to one lies between X^(1/3−epsilon) and X^(1/3+epsilon).

Thus the allowable-multiplier exponent is max(1/3,1−2alpha). The [balanced result](https://github.com/eliottcassidy2000/math/blob/db66eb5a0709847e6f572ff4285d613f43f9d4d7/research/weil_balanced_semiprime_multiplier_cubic_threshold_20261214.md) covers alpha=1/2 with any fixed balanced shell of positive size. The [balanced worst-case result](https://github.com/eliottcassidy2000/math/blob/471b3999f7d9810101824d73602acdef19ab4914/research/gilbreath_balanced_semiprime_worst_case_multiplier_square_root_barrier.md) is a different quantifier: some nearly equal prime factors need a multiplier of square-root size. This statement concerns a complete multiplier range and makes no assertion on the cost of finding one without knowing the factors.

## The short-factor regime is exact

A successful square gives two positive factors of kn of the same parity, a−b and a+b. The proper-gcd condition ensures that they can be assigned uq,vr for positive integers u,v with uv=k: one side is divisible by one of q,r but not the other, so the other side must supply the missing prime. For a first-center hit their larger value is at most sqrt(kn)+O((kn)^(1/4)), because a≤sqrt(kn)+1 and b²≤2sqrt(kn)+1. It follows in particular that k≫r/q, uniformly. For k≤2r/q we have larger value ≤sqrt(2)r+O(sqrt(r)), so v=1 for all sufficiently large r.

When v=1, parity forces u odd. Set s=uq. The condition a=ceil(sqrt(urq)) is equivalent to (s−r)²<4(s+r−1); this is exactly
```
r+2−2sqrt(2r) < s < r+2+2sqrt(2r).
```
At alpha<1/3, q=o(sqrt r), so the first odd multiple of q strictly beyond the lower edge lies inside the interval and has u≤2r/q. It also has u<r because q tends to infinity. The resulting pair supplies proper gcds. A smaller k could only have used v=1, so the formula is exact.

## Above and at the cubic factor scale

Put Q=X^alpha and R=X/Q². Then q is comparable to Q, r to X/Q, and rho=r/q to R; all constants can be absolute for the stated dyadic shell. Choose integers u,v with 1≤v≤B and |v rho−u|≤1/B using Dirichlet's pigeonhole argument. Thus u is comparable to Rv. At k=4uv set a=uq+vr and b=|uq−vr|. Then b≤O(Q/B), a≫v X/Q, and k≪R B². The first-center condition b²<2a−1 holds as soon as
```
v ≥ T = A Q³/(X B²)
```
with A a sufficiently large constant. Moreover v<q and u<r if B=o(Q), so the gcd reveals the two factors. If alpha=1/3 choose a sufficiently large constant B to have T<1; this handles every semiprime in that shell and yields k=O(X^(1/3)). The lower bound came from the larger factor r.

For alpha>1/3 take B=floor(X^(alpha−1/3+delta)), with 0<delta<min(epsilon/2,1/12). A failure implies there is an approximant with v<T. At a given v there are O(Rv) possible numerators; for each integer q in the shell an interval of radius 1/(vB) in rho has at most O(Q/(vB)+1) integer r. Summing when T≥1 gives O(X T/B + (X/Q)T²) exceptional pairs; when T<1 none can fail. These terms are O(X^(1−3delta)+X^(alpha+1/3−4delta)), both power-saving. The shell contains ≫X/log² X semiprimes by the prime number theorem in fixed relative intervals: one may take q in [Q,1.1Q] and r in [1.1X/Q,1.2X/Q]. The upper multiplier size is O(X^(1/3+2delta)); the opposite side follows from the [global thin-strip count](https://github.com/eliottcassidy2000/math/blob/515b09487b2b2f370528f83673457edef2dfe068/research/weil_gilbreath_multiplier_square_strip_count_20261214.md).

## Use and limits

The [contiguous rank-window lemma](https://github.com/eliottcassidy2000/math/blob/066629e0c764108a473969451b0e9459789852c9/research/gilbreath_full_history_rank_square_hybrid_3_probe_census_20261214.md) shows why this boundary is relevant: a complete physical window reaching beyond n^(1/3) forces a missed composite to be a two-factor label with its least factor above that threshold. It does not force balanced ratios or a law for full-fold selection. The centered inequality follows the marked [Chan–Pak seam](https://github.com/eliottcassidy2000/math/blob/a2af0558dd38d2f20b62305e5406a3c0fba0f339/05-knowledge/results/chanpak_changed_contacts_20261117/TWIN_SEAM.md); retaining the strict inequality and the discrete endpoint correction as distinct terms is analogous to [the tripartite two-scale stability modulus](https://github.com/eliottcassidy2000/math/commit/34e8fb7c33fcc0403456a30ab82efd756626f0a1). None of these transfers bounds the Gilbreath wall, the gap law, or the full-history hot set.
