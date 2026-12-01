# Digit-power fixed points, Farey rectangles, and exact tournament shifts

**Status (2026-12-01).** The decimal census is cited, not claimed new. The notes prove an even-base carry obstruction and give exact correspondences for the two-digit case, with checked base-132, Fermat, and tournament examples.

## The 88 and a finite height bound

For base \(B\), let \(F_B(N)=\sum d_i^k\) for the \(k\) digits of \(N\). The positive decimal fixed-point census is 88, or 89 when zero is included, by [Winter's original table](https://www.deimel.org/rec_math/dik2.htm). The relation to shifted aliquot fixed points is literal at the level of the question, \(F_B(N)=N\) versus \(s(N)=N+2\), but the height arguments differ. Here
\[
 B^{k-1}\le k(B-1)^k
\]
is necessary and eventually fails, since the ratio of upper to lower bounds is \(Bk(1-1/B)^k\). In base ten it fails at 61 digits and is decreasing thereafter, proving the familiar 60-digit cutoff.

One can search digit *histograms* instead of integers. A candidate histogram \((c_0,\ldots,c_{B-1})\) determines **one** target \(S=\sum c_i i^k\). Keep it precisely when the actual digits of \(S\) give the proposed histogram. Near the cutoff, if there are \(c\) maximal digits,
\[
 c\ge\left\lceil\frac{B^{k-1}-k(B-2)^k}{(B-1)^k-(B-2)^k}\right\rceil.
\]
For \(k=58,59,60\), this forces at least 46, 51, 56 nines. The replay independently rules out those three lengths and sweeps through twelve digits, not the full decimal census. In base 2 the only positive solution is 1. In base 3 the positive solutions are \(1,2,5,8,17\): the bound fails from \(k=8\) on and seven lengths are checked. The base-three \((122)_3=17\) is also the integer at the start of the [repaired \(11/7\) clock](https://github.com/eliottcassidy2000/math/commit/31c22b5e7be8d17f09548f7371b98ceebdb257e2). This identifies a common example, not a dynamical equivalence.

## Exact carry obstruction: where the \(+1\) moves live and the \(+2,+4\) moves cannot

In any base, two consecutive fixed points with at least two digits occur exactly by replacing a terminal 0 in a fixed point by 1. With no carry, \((w+1)^k-w^k=1\) forces \(w=0\). With a carry, resetting even one maximal digit subtracts \((B-1)^k\), more than the increase from incrementing one higher digit. If the new length changes, the larger integer is a power of \(B\), whose digit-power sum is 1. Thus the eight nontrivial consecutive decimal pairs in the [published census](https://oeis.org/A005188) are disjoint 0/1 pairs. Collapsing these eight pairs, but leaving single-digit points separate, gives 80 positive states.

**Even-base theorem.** If \(B\) is even, two fixed points cannot differ by a positive even \(s\le B\) unless they are both single-digit. For a same-length pair with \(k\ge2\), adding \(s\) either leaves the higher digits alone or advances their quotient by one. In the first case the power-sum increment is at least \(s^k>s\). In the second, the units digit cannot increase and its power increment is even. If advancing the quotient resets any maximal digit, the power-sum change is nonpositive: the first higher increase is smaller than the loss of one reset. If there are no resets, the single higher digit increment changes the sum by an odd amount, again impossible. If the length increases, the larger endpoint is \(B^k+t\) with \(0\le t<B\); its digit-power sum is \(1+t^{k+1}\), of opposite parity to \(B^k+t\). This proves an all-length exclusion of decimal \(+2,+4,+6,+8,+10\), including cases in which a carry is allowed.

## A two-digit inverse: unimodular Farey rectangles

Write \((a,c)_B=aB+c\) with \(0<a<B\) and \(0\le c<B\). The fixed-point equation becomes
\[
 a(B-a)=c(c-1).
\]
Necessarily \(c\ge2\). Since \(c,c-1\) are coprime, set \(u=\gcd(a,c),\ s=\gcd(a,c-1)\) and \(r=c/u,\ v=(c-1)/s\). Then \(a=su,\ B-a=rv\). This is the exact inverse of
\[
 (r,s,u,v)\in\mathbb Z_{>0}^{4},\quad ru-sv=1,\quad rv+su=B,
 \qquad (a,c)=(su,ru).
\]
For the reverse direction, the determinant equation forces the required coprimalities for the two gcds; the constructed digits satisfy the bounds since \(ru=sv+1\), and \(B=rv+su\) is larger than \(ru\). To see the last assertion without a case split, \(B\ge2\sqrt{rsuv}=2\sqrt{c(c-1)}>c\) for \(c\ge2\). The partner \(a\mapsto B-a\) exchanges the two product diagonals. The determinant says \(r/s\) and \(v/u\) are Farey neighbors, while
\[
 B^2+1=(r^2+s^2)(u^2+v^2).
\]
This is the same unit determinant that forces separate prime charts in the adjacent-clock theorem, but here it forces an **absolute** digit identity. For example \(r=2,\ s=1,\ u=t,\ v=2t-1\) gives a paired solution in every base \(5t-2\), \(t\ge1\).

The Gaussian form \((2a-B)^2+(2c-1)^2=B^2+1\) also gives the known count \(\tau(B^2+1)-2\). For even \(B\), choose the even real coordinate and positive odd imaginary coordinate; this keeps a quarter of the signed ordered sum-of-squares representations. For odd \(B\) both coordinates are odd, so requiring positive imaginary part keeps half, and \(\tau(B^2+1)\) has the extra factor two since \(v_2(B^2+1)=1\). Every odd prime divisor of \(B^2+1\) splits, so the sum-of-squares formula gives \(\tau(B^2+1)\) surviving points in either case. Remove the two invalid endpoints \((\pm B,1)\). All other points meet digit bounds: the positive odd coordinate is at most \(B\) and gives \(2\le c<B\) for \(B\ge3\); for \(B=2\) there are no remaining points.

For even \(B\) there is an explicit **labeled divisor chart**. Factor \(B+i=\varepsilon\prod_p\pi_p^{e_p}\) in \(\mathbb Z[i]\), where \(p=\pi_p\bar\pi_p\). Neither an odd prime nor both its conjugate factors can divide \(B+i\) since \(\gcd(B+i,B-i)\) divides \(2i\). For each rational divisor \(d=\prod p^{f_p}\) of \(B^2+1\), conjugate exactly \(f_p\) copies of each \(\pi_p\), retaining \(\varepsilon\), and choose the sign with positive imaginary part. Real-even/imaginary-odd parity is unchanged by conjugating any factor. Unique factorization then identifies the divisor with its pair \((2a-B,2c-1)\). Complementary divisors give \((a,c)\) and \((B-a,c)\).

## Base 132 and the Fermat transition

Decimal has no two-digit fixed point because \(10^2+1=101\) is prime. In contrast,
\[
 132^2+1=5^2\cdot17\cdot41,\qquad
 132+i=(2+i)^2(4-i)(5-4i).
\]
The ten proper nonunit divisors give exactly ten two-digit fixed points. Their five pairs are
\[
 (6,28)\leftrightarrow(126,28),\
 (8,32)\leftrightarrow(124,32),\
 (26,53)\leftrightarrow(106,53),\
 (48,64)\leftrightarrow(84,64),\
 (52,65)\leftrightarrow(80,65).
\]
This makes the old \(p^2qr\) chart's \(3+4+3\) divisor layers and its complement operation an exact digit model, not just a match of the number ten. The same 132 was the earlier square-dilation index of three square-sum anchors; the proof here uses \(132^2+1\), not the square-sum incidence conditions.

For \(B=2^{2^m}\), the two-digit count is \(\tau(F_{m+1})-2\). Thus in bases \(2,4,16,256\) there are no two-digit fixed points. At base \(65536\), \(F_5=641\cdot6700417\) gives exactly two. The determinant \(25\cdot409-4\cdot2556=1\) yields
\[
 (a,c)=(1636,10225),\ (63900,10225).
\]
Their values are \(107227121=409^2\cdot641\) and \(4187760625=25^2\cdot6700417\), which follow directly from the rectangle's sum-of-squares expressions. Another Fermat prime would give **no two-digit fixed points in its associated base**, but says nothing about whether any tournament Hamiltonian-path count is missing.

## Tournament contact test from the odd decimal cubes

The first nontrivial decimal odd fixed points, \(153,\ 371=7\cdot53,\ 407\), all have explicit small tournament realizations. The table gives all four corners of two selected arc switches on each *same* board. Counts order: neither, first alone, second alone, both.

| Central count | Vertices | Four counts | Mixed difference |
|---:|---:|---|---:|
| 153 | 7 | 153, 151, 155, 133 | \(-20\) |
| 371 | 8 | 371, 367, 375, 367 | \(-4\) |
| 407 | 8 | 407, 403, 409, 413 | \(+8\) |

The \(371\) switches are on disjoint vertex pairs yet fail to add. Independence in the digit histogram or the Farey chart is thus not a valid assumption for two physical tournament contacts: measure the mixed difference \(H_{11}-H_{10}-H_{01}+H_{00}\). Neither the decimal separation theorem nor this finite switch table proves an all-target construction.

There is nevertheless a clean shared finiteness principle. [Busch's strong-tournament minimum](https://www.combinatorics.org/ojs/index.php/eljc/article/download/v13i1n3/pdf) implies \(H(C)\ge3^{|C|/3}\) for nontrivial strong \(C\): check orders three to five, then adding three in the exact minimum formula multiplies by 5. Strip singleton strong components from a tournament of count \(N>1\); its remaining components multiply to \(N\) and together have at most \(3\log_3 N\) vertices. Equality occurs for joins of directed triangles and forces that form. Thus membership of each prescribed \(N\) has an absolute finite search, like each histogram, but checking one \(N\) is not uniform coverage of all \(N\).

Run `node replay.js` for the histogram checks, divisor chart, the formula in bases 2 through 300, and the exact tournament counts.
