# Positive integer height tariff and moving-root scalar census through 65,535

Cycle 61/223, 000046 (manifest only; independent pure combinatorics). After [full mixed-modulus chart reachability](https://github.com/eliottcassidy2000/math/commit/efcba5bbb8bf0480a235c130bcb76609c273beda), switch from residue saturation to exact positive height. The physical P,K,M transfer is the repository's established rooted tournament grammar.

## A genuine logarithmic positive-word bound
Any h reachable by this grammar has a witness of order at most 1+floor(log_(3/2)(2h)). Delete trailing P letters, which don't change h, and any initial K loops on the singleton. For the remaining word, regard every run P^s followed by an active K or M as one block.

For any actual state, u≥h≥g≥1, 0≤e≤g, observed inductively from the three updates (or by the path-cover interpretation). Immediately after each K/M we also have u≤2h: K gives u'=2u−g≤2(h−e+u), M gives u'=h+u≤2(h−e+u). After a P run with s≥1, u≥2h.

For an actual noninitial K-chart state, x=u−g≥2g. First such K can arise from P (u_old≥2h_old≥2g), giving x'=2u_old−2g≥2g; or M (u_old=h_old+g−e_old and h_old−e_old≥g), again giving x'≥2g. Subsequent K doubles x. The only x=0 K state reachable is the singleton idle loop. On an actual M state, h−e is the previous u, at least previous h=g; hence u=h+g−e≥2g. So K with no preceding P multiplies u by at least 3/2 (K chart even ≥5/3), and M with no preceding P multiplies u by at least 3/2 because h≥u/2. M from the seed has factor2. With s≥1 preceding sources, K grows u by at least 2^(s+1)−1 and M by at least 2^s+1/2, both ≥(3/2)^(s+1). Thus after the normalized word of L letters u≥(3/2)^L while final u≤2h. This proves the order bound and yields a certificate of O(log h) letters, verifiable by exact integer arithmetic on the fixed registers. No finite-state residue argument is needed.

## Exact scalar census by bounded active states
Retain just states immediately after an active move (plus seed), with h≤X. For any such state enumerate P^s K and P^s M for s=0,1,... while the next h≤X. Since height never decreases and trailing P is irrelevant to scalar h, this gives the ENTIRE reachable scalar set up to X for this grammar. No arbitrary order cap is necessary. At active endpoints u∈[h,2h], g≤h and e determined by either K or M chart. Therefore at most O(X³) states and O(log X) outgoing blocks per state. The tuple can be packed using (h,u,g,chart bit) with the wall shared between charts.

Exact JavaScript arithmetic replay with integer packed states (all integers below 2^53): at X=65535, 4,589,410 distinct active states and 32,739 odd scalar values. Exactly these 29 odd values are absent from this restricted grammar:
7, 13, 21, 41, 43, 55, 67, 77, 83, 163, 173, 231, 233, 247, 251, 277, 299, 421, 449, 503, 533, 569, 583, 637, 821, 1067, 1339, 1861, 2647.
The missing set stabilized already below 8192 and remained identical through 65535. This is a complete finite computation of the moving-root grammar, not evidence that the global missing set is finite or that there are other Chan–Pak exceptions. At X=127,511,2047,8191,32767,65535 the active state totals were 448,3443,27219,213018,1648930,4589410. The spectrum is much richer than the single-active-module palette spine even though both have full residue coverage.

## Next magnitude gate
The common wall e=g,u=h allows an exact return PM from any active predecessor (h,e,u,g), with new (H,G)=(h+2u,h). Further K steps on the wall produce H=h+2^(r+1)u. Therefore a constructive induction proving wall coverage beyond a bound may use predecessors of height at most H/3, but requires choosing the actual near-wall u in the range h≤u≤2h. If u=h+d, the first return gives H=3h+2d. This reduces the scalar induction to a short set of near-wall gap controls rather than uncorrelated full state coverage. A finite probe through8191 finds 4054 of 4096 odd h on the wall, while fixed d=1,2,3 occur at 1537,21,568 distinct heights respectively; a constant single gap cannot yet be assumed. Next test the feasible band of actual d and predecessor h, not merely congruence.

## Archive joins
- [Frozen word height pressure](https://github.com/eliottcassidy2000/math/commit/d857997a8a908812005e45317e45a512ed53c92e): price actual positive words instead of fixed-length surrogates.
- [Reversible tournament branch code](https://github.com/eliottcassidy2000/math/commit/49988a89eedce166a5ce174f0697db7c75423c62): prior double-cone spine sparsity and exact inverse; confirms that grammar choice matters.
- [Scalar deadline from prime-wheel height](https://github.com/eliottcassidy2000/math/commit/8c66b75606af24a7801af97f1c106e43b67bfd80): a named height fence can replace a purely residue condition in a different proof domain.
The full [Chan–Pak conjecture](https://www.math.ucla.edu/~pak/papers/DominoPermanent16.pdf#page=17) remains open.