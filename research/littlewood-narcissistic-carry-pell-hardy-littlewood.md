# Narcissistic-number gaps, Pell pairs, and the twin-prime carry cutoff

## Audit of the sequence

The entries count **positive** pluperfect digital invariants, not the values of the invariants. In base b, a k-digit integer N is counted when N = Σ digit^k. I parsed [Dik Winter’s original base 2–16 table](https://deimel.org/rec_math/dik2.htm), checked each listed numeral with integer arithmetic, and deduplicated per base. This verifies the entries and their counts against that census, not an independent exhaustive search for missing numerals. To replay: for each b/k group, loop through the digit strings, Horner-evaluate in base b, compare with the power sum, then put the resulting integers in a set and test N+h by membership. Winter's [account of his computation](https://deimel.org/rec_math/dik1.htm) explains why the histogram quotient is needed; the project's [radix-carry/orbit dictionary](https://github.com/eliottcassidy2000/math/blob/553dd1014cab558bf86b8a072a21570b11cf13b1/05-knowledge/results/radix_carry_moments_and_tournament_orbit_dictionary_20261205/README.md) gives the histogram-and-replay construction.

| b | positives | factorization | nontrivial | change | longest | gap-1 pairs, multidigit |
|---:|---:|:---|---:|---:|---:|---:|
| 2 | 1 | 1 | 0 | – | 1 | 0 |
| 3 | 5 | 5 | 3 | 4 | 3 | 0 |
| 4 | 11 | 11 | 8 | 6 | 4 | 1 |
| 5 | 17 | 17 | 13 | 6 | 14 | 1 |
| 6 | 30 | 2 × 3 × 5 | 25 | 13 | 18 | 4 |
| 7 | 59 | 59 | 53 | 29 | 23 | 4 |
| 8 | 62 | 2 × 31 | 55 | 3 | 29 | 4 |
| 9 | 58 | 2 × 29 | 50 | -4 | 30 | 10 |
| 10 | 88 | 2^3 × 11 | 79 | 30 | 39 | 8 |
| 11 | 134 | 2 × 67 | 124 | 46 | 45 | 10 |
| 12 | 87 | 3 × 29 | 76 | -47 | 51 | 6 |
| 13 | 201 | 3 × 67 | 189 | 114 | 61 | 12 |
| 14 | 103 | 103 | 90 | -98 | 64 | 4 |
| 15 | 202 | 2 × 101 | 188 | 99 | 67 | 10 |
| 16 | 293 | 293 | 278 | 91 | 73 | 19 |

At base 15, **202** distinct positive strings pass. Including zero gives 203 there, but also adds one in every other base, so it cannot account for 203 as a lone replacement under the same convention. The supplied 203 = 7 × 29 is not interchangeable with 202 = 2 × 101. Likewise decimal 88 becomes 89 with zero, whereas the [88 self-converse tournaments at order seven](https://github.com/eliottcassidy2000/math/blob/553dd1014cab558bf86b8a072a21570b11cf13b1/05-knowledge/results/radix_carry_moments_and_tournament_orbit_dictionary_20261205/README.md) come from exactly two twisted Burnside terms, 64 and 24, and do not change with this convention. In the count table the composite coincidences 58/87 and 134/201 are two pairs of the form (2p,3p), for p=29 and 67, with no identified fixed-point map; switching from all positives to nontrivial entries destroys both ratios. Increasing the maximum length does not force increasing the count. These are numerical controls, not implications for primes.

## Exact short-gap rule

For b >= 3, suppose N and N+h are both k-digit invariants with k>=2 and 1<=h<b. Without a units carry, d changes to d+h, and (d+h)^k − d^k = h is possible only for d=0,h=1. Conversely replacing the final 0 by 1 (or 1 by 0) preserves the equality on any multidigit invariant. This gives an exact count of adjacent pairs from the terminal-zero orbit.

With a units carry, write d for the old last digit, d'=d+h−b<d for the new one, t for the number of b−1 digits immediately above d, and a<=b−2 for the first higher digit that can increment. Since we kept k fixed, a exists. The integer equality forces

    (a+1)^k − a^k − t(b−1)^k − (d^k−d'^k) = h.

If t>=1, the left side is negative. Thus every carried hit changes exactly two digits. For each admissible d there is at most one a, because Δ_k(a)=(a+1)^k−a^k strictly increases. Also h+(b−h)^k <= Δ_k(b−2), since d>=b−h and d^k−(d−(b−h))^k increases with d. This last inequality is a necessary, not sufficient, height fence.

For h=2, if d=b−1, even the largest possible Δ gives a left side at most 1−(b−2)^k < 2. If d=b−2, then d'=0 and every a<=b−3 gives too small a difference. Thus a=b−2 and (b−1)^k−2(b−2)^k=2. Modulo b−2 this forces b−2=1; then k=2. The candidate 11_3 and 20_3 (4 and 6) fails the invariant test. Across a digit-length boundary at distance two the upper number must be b^k or b^k+1, whose new power sum is only 1 or 2, never its value for b>=3. Base 2 has only 1: k>=3 violates k>=2^(k−1), while direct check excludes k=2. Therefore **there is no gap-two pair involving a multidigit invariant in any integer base**.

The stronger census coincidence is that for b=2 through 16 there is no gap 2<=h<b with a multidigit lower endpoint. It fails immediately at b=17, where (245,261) = (14·17+7,15·17+6) are two-digit invariants: 14²+7²=245 and 15²+6²=261.

## An infinite Pell family of carried short gaps

Set the two leading digits to b−3 and b−2, respectively, and demand last digits d>e. The two square equalities are equivalent to d(d−1)=3(b−3), e(e−1)=2(b−2). Put x=2d−1, y=2e−1. Eliminating b gives 2x²−3y²=−25. From (13,11), apply

    (x,y) -> (5x+6y, 4x+5y).

This preserves the norm, oddness and x²≡1 mod 3. Hence b=(x²−1)/12+3 is integral and the two equalities hold. The orbit has y>=11 and increasing: the norm implies x>y, and d<b follows from d>=7 and b=d(d−1)/3+3. The gap is b−(x−y)/2, positive and strictly less than b. First three bases and gaps: (17,16), (1433,1421), (140187,140068). Thus neither the census gap alone nor a ban on deep carries is a substitute for the equation at the seam.

## Transfer to the Hardy–Littlewood triangle: upper-bound the exceptional seam

What transfers is the split into **named carry classes + aggregate remainder**, not the digit-power equation. Retain the [critical rectangle](https://github.com/eliottcassidy2000/math/blob/ff292b69be505e33ceadee7d8a51aa6da878976a/research/hardy-littlewood-far-edge-reciprocal-envelope-logarithmic-band.md) notation t=log X, Y=X/t, with P and X−Q both comparable to Y. Write A(h) for the actual count of (n,n+2,n+h,n+h+2) all prime at admissible separation h in that rectangle and S(h) for the four-form singular series.

**A localized upper sieve removes one extra power of log X from the needed size of the good-shift set.** At a fixed h sieve on the actual interval for n, whose length is at most O(Y); use Y as a scale for the sieve even for short intervals. For squarefree d the forbidden residue count in that interval is length·ν(d)/d+O(4^ω(d)), by CRT. The [combinatorial fundamental lemma, Corollary 19](https://terrytao.wordpress.com/2015/01/21/254a-notes-4-some-sieve-theory/) with D=Y^(1/2), z=D^(1/s) and fixed large s gives main term O(Y V(z)) and error O(Y^(1/2) log³Y), since 4^ω(d)<=τ₄(d). The sieve dimension bound is uniform in h: ν(p)<=4, with the factors at 2,3 fixed on admissible shifts. Prime values <=z add at most 4z+O(1). For p>z the normalized individual factors are at least 1−O(p⁻²), so Mertens gives V(z) ≪ S(h)/t⁴. The same generic factors and fixed small factors bound S(h) below by a positive constant on admissible h. Thus uniformly **A(h) ≪ S(h)Y/t⁴**, independent of the magnitude of h relative to Y.

For an arbitrary exceptional set E of admissible shifts, the same estimate also bounds the total calibration weight S(h)W(h). Since S(h)≪(log t)² (split the factors at p=t and use log|h(h−2)(h+2)|≪t for the larger primes), it suffices to allow

    |E| = o(Y/[t (log t)^2])

and require A(h)−S(h)W(h)=O(Y/t^(5+c)) outside E for fixed c>0. This makes the total error o(Y²/t⁵), the relative o(1/t) needed by the critical rectangle. The previous global upper bound paid X rather than Y on a discarded shift and thus allowed only O(Y/t^(2+c)). Inadmissible h contribute O(Y) all together: at least one of the four forms takes value 2 or 3, giving a bounded number of points on each line h. Use the [two-log calibration](https://github.com/eliottcassidy2000/math/blob/d80edf3f9fc4cb2ceba66c6c2b497d7d2cded49a/research/littlewood-hardy-littlewood-far-edge-polylogarithmic-series-error.md), not a flat t⁻⁴ replacement.

**A small named ternary register really does suffice for the carry tail.** Every twin start n>3 has j=v₃(n+1)>=1. Adding 2 turns the units digit 2 into 1, and propagates the carry through the remaining j−1 terminal 2s. For j>=J the start lies in n≡−1 mod 3^J. If 3^J is polylogarithmic in X, write n=3^J v−1 and apply the same upper sieve, now to the two forms 3^J v±1 on a v interval of length O(Y/3^J). Outside 3, the forbidden class counts are precisely the ordinary twin counts; at 3 there is no forbidden class. The bound is O(Y/(3^J t²)), uniformly at either end of the rectangle. Multiplication by the unconditioned upper bound O(Y/t²) for the other end bounds the deep-carry part by O(Y²/(3^J t⁴)). The model has the same upper bound from the residue density (the geometric tail is exactly 3^(1−J) conditional on the mod-3 admissible class). In particular J=ceil((1+c)log₃ t) is enough to discard the tail below critical error. This calibration makes the state budget O(log log X); it does not prove that actual twin starts follow the geometric law or supply the signed arithmetic estimate on the shallow states.

In short: the carry test is exact for the digital fixed points; the sieve pays for exceptional shifts and deep carries in the prime model. The needed positive main term, or equivalently enough signed cancellation in the surviving twin-twin correlations, is not proved here.
