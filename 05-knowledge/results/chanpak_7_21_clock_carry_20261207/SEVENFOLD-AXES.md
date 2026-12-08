# The sevenfold axis: a balanced divisor packet is not a multiplication rule

Follow-up to the [two-flip carry](README.md), the [F=U+S divisor coordinates](../trijection_reset_20261020/arithmetic.md), the [SCC grade](../collatz_mod12_quadruples_and_divisor_grades_20261126/README.md), and the [three-component formulation of Chan–Pak](../chanpak_ternary_buckets_20261122/DIVISOR-TYPES.md). All realizations below are literal; Chan–Pak remains open.

## 1. The two rays put the factor 7 in different places

Write \(A_s=6669\,2^s-187,\ B_s=8073\,2^s-187,\ s\ge1\), and read their physical diagrams \(h,3h-2,3h,3h+2\). From \(2^s\bmod7=1,2,4\), the only 7-divisibilities are:

| \(s\bmod3\) | A diagram | B diagram |
|---|---|---|
| 0 | \(A_s,\ 3A_s\) | \(3B_s+2\) |
| 1 | none | none |
| 2 | none | \(3B_s-2\) |

Thus **only the first source ray** hits 7 once in three phases. The second source never does, but its outer children offer two different phases. All upper children on both rays have a permanent factor 13, because \(3h+2\) has constant term \(-559=-13\cdot43\) and slope a multiple of 13. In particular the B upper-child hit at 7 can never be an irreducible \(7p\) target: it already has both 7 and 13 as factors and the height exceeds 91. The B lower-child hit has no such forced 13.

In each active phase write \(s=r+3k\). The relevant height is \(a8^k-b\) with \(a,b\) units modulo 7 and \(a\equiv b\bmod7\). At depth \(e\) the shift \(k\mapsto k+7^{e-1}t\) changes the height by \(7^e t a8^k\bmod7^{e+1}\). Hence there is exactly one class of \(k\bmod7^{e-1}\) at depth at least \(e\). The first three levels, indexed by \(k\), are:

| height (phase \(r\)) | \(v_7\ge2\) mod 7 | \(v_7\ge3\) mod 49 | \(v_7\ge4\) mod 343 |
|---|---:|---:|---:|
| \(A_s\) (0) | 1 | 1 | 197 |
| \(3B_s-2\) (2) | 1 | 36 | 330 |
| \(3B_s+2\) (0) | 6 | 27 | 223 |

This selects the valuation exactly, not the primality of the remaining cofactor.

## 2. The old balance sees the marked square

At the first source hit \(s=3\),
\[
A_3=53165=7^3\cdot5\cdot31,\qquad
A_3/7=7595=7^2\cdot5\cdot31.
\]
The proper, nontrivial divisor convention gives \((F,U,S)=(14,3,7)\) at the source, \((10,3,7)\) after stripping one 7, and \((6,3,6)\) after stripping two. Only the middle one is balanced: it is the one square over the three-prime support. The last number is \(7\cdot5\cdot31=1085\). On the other hand \(A_{12}=7\cdot3902291\) has valuation one and prime cofactor; the cofactor is balanced as a prime but its septuple is not.

In fact for a positive integer \(m\) coprime to 7, the balanced levels in \(7^e m\), counting only \(7^e m\ge2\), are completely determined:
- \(m=1\): levels 1 and 3.
- \(m=q,\ q^3,\) or \(q^2rs\) with distinct indicated primes: level 0 only.
- \(m=q^2r\) with distinct primes: level 1 only.
- \(m=qr\) with distinct primes: level 2 only.
- No other levels or primitive parts.

This is direct comparison with the inherited three shapes \(p,p^3,p^2qr\). For any prime multiplier, not just 7, no eligible \(N,pN\) are both balanced. In particular a prime \(p\ne7\) and \(7p\) cannot be represented as a pair by simply demanding balance of both. The single exceptional pure-7 chain has balanced counts 7 and 343, with 7 absent as a tournament height and 343 attained. Balance and realizability genuinely read different axes.

## 3. An exact obstruction to using either fork by itself

Modulo 351 the two source and three child readings lie in
\[
\{164,139,141,143\}.
\]
Multiplying this set by 7 gives \(\{95,271,285,299\}\), disjoint from the original. Thus even comparing across all widths, both rays, and every branch produces **no pair of heights in ratio seven**. The obstruction survives arbitrary later joins with cyclic triangles: the three 3-free readings are the source and outer children, while the middle child is just three times the source. If two lifted heights are in ratio 7, their 3-adic valuations agree; strip the common power of 3 and apply the same test. This is why a phase that finds an isolated \(7p\) cannot by itself solve the two-axis selector problem.

## 4. Literal crossed witnesses on the two axes

Take the missing partner from a **different** architecture: a transitive binary spine plus one apex. Reading a binary number \(y\) most significant first, the apex beats the positions marked 1. The ordinary height is \(1+f(y)\), with \(f(0)=0,\ f(2v+1)=f(v),\ f(2v)=f(v)+v+(v\bmod2)\), by the [odd-cycle inversion formula](../path_cycle_arc_gain_spectra_20261202/README.md). The recurrence gives the following exact matches. Trial division through the square roots verifies the two cofactors are prime.

| \(p\) | Ordinary one-apex address | Where the carry produces \(7p\) | Balanced height \(21p^2\) | Order of joined witness |
|---:|---:|---|---:|---:|
| 13,759 | 13,888 | \(3B_2-2=96,313\), lower-branch address 1462 | 3,975,511,701 | 37 |
| 3,902,291 | 4,963,692 | \(A_{12}=27,316,037\), source address 1245173 | 319,785,376,022,301 | 56 |

The second source is the one in the original carry theorem. The new cofactor witness is literal and does not rely on a prior finite coverage claim. In each row take the ordered join of a directed triangle, the \(p\)-board and the \(7p\)-board. The result has exactly three nonsingleton SCCs of heights \(3,p,7p\). This is the older balanced test \(21p^2 = p^2\cdot3\cdot7\) made concrete: four prime tokens, but 7 must be glued to p because 7 and 21 are absent. In fact any three-nonsingleton-component witness at \(21p^2\) must have this multiset: the sole merge of two prime tokens has to involve 7 and cannot use 3. This is an exact joint test, not a claim the *two partner boards* differ by one edit.

## 5. A repeatable cofactor selector cannot be just one periodic binary block

This restricts one natural next proof attempt, not general one-apex boards. In the one-apex architecture, try addresses consisting of a fixed prefix, k copies of a fixed r-bit block with value \(a\), and a fixed suffix. Put \(B=2^r,\ u=B-1-\mathrm{rev}_r(a)\), \(e=[a<B/2]\), \(p(a)=a\bmod2\). Once one copy has been appended, parity at the seam is stable, and appending a copy sends \((t,f(t))\) to
\[
(Bt+a,\ f(t)+u t+f(a)+e\,p(a)).
\]
Thus after adding any fixed suffix the reading is \(\alpha B^k+\beta+\gamma k\), with \(\gamma=f(a)+e\,p(a)-ua/(B-1)\). For any nonconstant block \(\gamma>0\): on the cyclic block let \(M\) count immediately adjacent oriented \(10\) pairs and \(c_d\) count \(1\)-to-\(0\) pairs at cyclic forward distance \(d\). The weighted inversion formula gives
\[
\gamma=M-\frac{\sum_{d=1}^{r-1} c_d2^{d-1}}{B-1}.
\]
To verify this, expand \(ua/(B-1)\) by bits, subtract the linear-order inversion weights \(2^{j-i-1}\), and retain the cyclic wrap; the additional unit weights in \(f(a)+e\,p(a)\) count exactly the \(M\) adjacent cyclic transitions. Each pair counted in \(c_d\) spends at least one transition from 0 to 1 on its complementary arc of length \(r-d\), so \(c_d\le M(r-d)\). Thus the weighted sum is at most \(M(B-r-1)\) and \(\gamma\ge Mr/(B-1)>0\).

By contrast the A cofactor in phase \(s=3k\) is \((6669\,8^k-187)/7\); the B lower cofactor at \(s=3k+2\) is \((96876\,8^k-563)/7\). Matching either for infinitely many unbounded \(k\) would first force growth base \(B=8\) and then force \(\gamma=0\). For a constant block the exponential coefficient is an integer, including after any fixed suffix, while those two coefficients have denominator 7 in lowest terms. (A bounded reading cannot match either cofactor.) Hence the two explicit crossed matches do not extend by this single-block strategy. The next selector must vary more than one part of the address, or change the core.
