# Near-square multiplier certificates miss genuine finite-hot prime packets

**Unconditional for every fixed initial audit.** The finite [Hart census](https://github.com/eliottcassidy2000/math/blob/d6c46ddbe1049fe416b712ebbf4f0282e52ada6c/research/gilbreath_actual_hot_hart_multiplier_square_bank_20261214.md) is not a uniform certificate method. On the [genuine prime packets with arbitrarily prescribed fixed initial heat](https://github.com/eliottcassidy2000/math/blob/ff104754036b4c0a838e17aec53668914ed34a80/research/weil_gilbreath_finite_hot_factor_private_prime_rank_packets_20261214.md), almost all of the supplied launches evade **every** multiplier $k\le X^{1/3-\epsilon}$, even if chosen separately for each trial from the whole interval. This is a bound on multiplier size in a prescribed thin square strip, not a lower bound on the number of probes by an unrestricted factoring algorithm.

## Count the thin strip over all multipliers

Fix a nonnegative integer $J$. Say a positive integer $n\in[X,3X]$ is hit if
```
a² − b² = kn,   a,b integers, b≥0,
ceil(sqrt(kn)) ≤ a ≤ ceil(sqrt(kn))+J,
1 ≤ k ≤ K.
```
Ignore the proper-gcd test; this only enlarges the hit set. For all $1\le K\le X$ its size is
```
O_J((X^(3/4) K^(3/4) + sqrt(X) K) log(2K)).
```
Indeed the two factors $u=a-b>0$, $v=a+b>0$ are at most $C_J\sqrt{kX}$, and $0\le v-u\le C_J(kX)^{1/4}$. Since $k\mid uv$, some divisor $d\mid k$ has $d\mid u$ and $e=k/d\mid v$ (allocate each prime-power contribution, or take $d=\gcd(k,u)$). Set $S=C_J\sqrt{kX}$, $B=C_J(kX)^{1/4}$. Enumerate the coordinate constrained to multiples of $\max(d,e)$ first from its whole interval, then the remaining coordinate within the width-$B$ interval adjacent to it. The number of pairs is at most
```
(S/max(d,e)+1)(B/min(d,e)+1)
  = O_J(X^(3/4) k^(-1/4) + sqrt(X)).
```
Here $SB/(de)\ll_J X^{3/4}k^{-1/4}$, $S/\max(d,e)\ll_J\sqrt X$, and $B\ll_J\sqrt X$ because $k\le X$. Sum over divisors and use $\sum_{k\le K}\tau(k)\ll K\log(2K)$ and partial summation for the weighted sum. This count requires neither primality of the trial label nor coprimality of multiplier and trial. For scale comparison, already at $k=1,J=0$ the enlarged square-hit set on $[X,3X]$ has order $X^{3/4}$: for each $a$ in an interior interval of length comparable to $\sqrt X$, there are order $X^{1/4}$ choices of $b\ge0$ with $b^2<2a-1$; their $n$'s are distinct because $a=\lceil\sqrt n\rceil$.

## Transfer to genuine consecutive-prime packets

Fix the audit depth, heat, rank reach, and a fixed admissible finite menu in the linked packet theorem. It gives at least $cX/(\log X)^A$ central launches in every sufficiently large dyadic interval. At every designated launch and address in those packets the trial is a genuine composite before the next prime and each prescribed initial fold height exceeds the heat threshold. Each trial label comes from at most a constant number of central launches, because the entire packet has a fixed physical span. Throw away packets where any designated label is hit. For $K\le X^{1/3-\epsilon}$, $0<\epsilon<1/3$, the first summand is $O(X^{1-3\epsilon/4}\log X)$ and the second is $O(X^{5/6-\epsilon}\log X)$; both are little-oh of the launch lower bound. Therefore all but a vanishing proportion of the supplied central launches survive. The same proof allows $K=\lfloor X^{1/3}/(\log X)^C\rfloor$ for any fixed $C>4(A+1)/3$.

This proves a limitation even for adaptive multipliers subject to the same size cap and for any fixed number of adjacent Fermat offsets. It does **not** assert heat at the full historical cutoff or obstruct factoring via unrestricted multipliers, a much wider square strip, or another algorithm. It says nothing about the full Gilbreath wall or the optimal anchor-saving coefficient.

## Archive mechanisms used in the count

- [Fixed precision versus exact carry](https://github.com/eliottcassidy2000/math/blob/4f344dc9bf7204ed6e3c8702e31452298c6b93a1/01-canon/theorems/THM-4082-mahler-renormalized-linear-chart-and-exact-bit-defect.md): keep the midpoint-distance tolerance $J$ explicit rather than treating close factor pairs as unrestricted certificates.
- [Chan–Pak twin seam](https://github.com/eliottcassidy2000/math/blob/a2af0558dd38d2f20b62305e5406a3c0fba0f339/05-knowledge/results/chanpak_changed_contacts_20261117/TWIN_SEAM.md): retain the common center and signed displacement. Here the original square equation becomes marked coordinates (u,v); congruence conditions get separated from displacement.
- [Actual singleton-band budget](https://github.com/eliottcassidy2000/math/blob/412bb3ce86d5dbc7d74494674c029ee968f0dfb8/research/gilbreath_universal_anchor_singleton_band_slack_bound_20261214.md): count available marked positions, not how often the same witness is tried. Our bound counts hit labels (via a divisor cover), before pulling back to distinct launches; the bank optimization itself is a different problem.
