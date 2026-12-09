# Magic squares, the rank-0/1 converse boundary, and three precise meanings of 27

## What was located and reproduced

The exact claim that an agent *used* OpenAI's converse may refer to a separate work-in-progress; I did not locate a public proof with that step. The strongest close public match I found is Kacper Bąk's [The Marked Ranks of Magic Squares of Squares](https://aixiv.online/abs/2612.02222), with [source and replay](https://github.com/i-kacba/effective-heights-lean/tree/ranks-preprint-aixiv-1). It is a rank restriction, not nonexistence. Its numerical cutoff uses a Selmer calculation and Gross–Zagier–Kolyvagin, not the OpenAI 2-converse. I reproduced its complete finite rank cutoff independently, including a separate enclosure of all thirteen derivatives, and reconstructed the short-relation gate. This is not a new proof of the paper's full height estimates.

### The two actual curves and where the converse stops

Any \(3\times3\) magic board has nine entries \(m+iS+jD\), with \(-1\le i,j\le1\), in a fixed magic permutation. Write \(\mu\) for the line sum. Summing the four lines through the center gives \(4\mu=3\mu+3m\), so opposite entries sum to \(2m\); recovering the remaining cells from the two chosen top corners gives the formula. For fixed \(i\),
\[
 P_i=\left(m+iS,\ \sqrt{(m+iS-D)(m+iS)(m+iS+D)}\right)
 \in 2E_D(\mathbb Q),\qquad E_D:y^2=x^3-D^2x .
\]
The y-coordinate exists by the square hypothesis. Membership in \(2E_D\) is the full-2-torsion halving test: \(x,x-D,x+D\) must be squares. Exchange \(S,D\) for the other triple. This is the [Robertson/Bremner dictionary](https://matwbn.icm.edu.pl/ksiazki/aa/aa88/aa8837.pdf#page=2). It keeps the three marked points on each axis rather than just counting all rational points.

The [marked-rank theorem](https://aixiv.online/pdf/2612.02222v1#page=3) gives ranks at least two on each axis and at least three on one. The proof couples the two height systems: if the Gram matrix of an axis is not positive definite, the coupling forces a large height lower bound on the marked lattice of the other axis. In rank two, its lattice discriminant bounds the coefficients of the primitive relation via the signed \(2\times2\) minors. The remaining possibilities have max coefficient at most two; the local checks below exclude them. This is a real use of a three-point Gram matrix, distinct from a two-row or ambient rank test.

The [pointwise 2-converse](https://github.com/openai/math/tree/main/preprints/A-pointwise-2-converse-for-elliptic-curves-with-rational-two-torsion-October-7-2026) assumes \(c_2=\operatorname{corank}\operatorname{Sel}_{2^\infty}\in\{0,1\}\). Rational 2-torsion alone is not enough. Since the Mordell–Weil rank is at most this corank, the marked-rank result forces both actual axes outside its domain if a board exists. In particular “all such congruent-number curves have low rank” is false, as the rank-three certificate below directly shows.

A separate use on an auxiliary low-corank family could still be meaningful; it would need an explicit map proving that every board supplies one of those auxiliary curves and forces the contradictory behavior. I found no such map in the public marked-rank paper. For finite rank screening, an independently certified Selmer corank upper bound of one already excludes a rank-two axis algebraically; the converse then gives analytic rank and finiteness, not the needed universal low-corank *premise*.

## Independent replay of the finite cutoff

The [JavaScript replay](../../04-computation/magic_square_rank_cutoff_replay_20261209.js) uses Euler's criterion and binary Gaussian elimination on Monsky's 2-descent matrices, not PARI's rank routines. For \(1\le n<1254\), the 762 squarefree inputs have nullities \(0,1,2,3\) with counts \(207,373,169,13\), respectively. Nullity is the rank upper bound after removing rational 2-torsion. For the thirteen exceptions the global root number is \(-1\) (the usual \(5,6,7\bmod8\) congruent-number classes), and the conductor is \(32n^2\) for odd \(n\), \(16n^2\) for these even \(n\). I independently obtained these conservative intervals:

| \(n\) | lower bound for \(L'(E_n,1)\) | upper bound |
|---:|---:|---:|
| 205 | 11.201 | 11.339 |
| 221 | 7.525 | 7.670 |
| 438 | 16.300 | 16.447 |
| 445 | 9.490 | 9.632 |
| 582 | 19.329 | 19.476 |
| 646 | 9.549 | 9.700 |
| 791 | 7.489 | 7.643 |
| 799 | 6.261 | 6.415 |
| 901 | 11.225 | 11.378 |
| 943 | 14.350 | 14.504 |
| 959 | 11.910 | 12.064 |
| 1158 | 21.492 | 21.641 |
| 1205 | 8.561 | 8.705 |

The calculation evaluates
\[
 L'(E_n,1)=2\sum_{j\ge1}\frac{a_j}{j} E_1(\alpha j),\quad
 \alpha=2\pi/\sqrt{N},\quad E_1(x)=\int_x^\infty e^{-t}\frac{dt}t .
\]
The first formula follows from the split weight-two Mellin integral with sign \(-1\). The Euler coefficients use direct prime-field counts on \(E_1\), quadratic twist, and the prime-power recurrence; the bad factors are additive. For an independent interval method set \(H=16\) and use the decreasing function \(e^{-\alpha u}/u\) on the grid \(u=k/H\). Its integral on a cell is bounded by \(r^{k+1}/(k+1)\) and \(r^k/k\), \(r=e^{-\alpha/H}\). Bound \(r\) by two alternating Taylor truncations using integer bounds on \(\pi,\sqrt N\), then propagate fixed-point intervals with outward rounding. Bound the omitted tail using \(|a_j|\le 2j\) and \(E_1(t)\le e^{-t}/t\). This does not reuse the source's Arb derivative bounds. Gross–Zagier–Kolyvagin puts all thirteen at rank one.

**Rank exactly 3 at 1254 by an explicit certificate.** Monsky nullity is three. The [published points](https://github.com/i-kacba/effective-heights-lean/blob/ranks-preprint-aixiv-1/squares/classes/ranks-5000.jsonl) \((-912,25992),(1650,43560),(-528,26136)\) satisfy the curve equation by substitution. Under the first full 2-descent coordinate \(x\) modulo rational squares, their classes are \(-57,66,-33\), while \((0,0),(1254,0)\) have classes \(-1,1254\). These five classes are independent. If the exponents of \(1254,-57,66,-33\) in a square product are \(t,a,b,c\in\mathbb F_2\), the valuations at \(2,19,11,3\) give \(t+b=0,t+a=0,t+b+c=0,t+a+b+c=0\), so all four vanish. The sign then kills the exponent of \(-1\). Since \(E(\mathbb Q)/2E(\mathbb Q)\) has dimension rank plus two here, this proves rank at least three as well as the upper bound.

Thus \(1254\) is exactly the first positive squarefree class giving rank at least three. Together with the cited global marked-rank theorem, this proves the class cutoff for a hypothetical board; it does not exclude larger classes or prove that any rank-three class produces a board.

## The common-board relation and its ternary lifts

For a primitive board the mod-4 and mod-3 square constraints force both differences divisible by \(4\) and \(3\). Otherwise a three-term progression includes a nonsquare residue (for step 2 mod 4, its first two entries suffice). All nine entries consequently share their square residue in either modulus; primitivity forces all roots odd and prime to 3. Odd squares are \(1\bmod8\), so \(24\mid D,S\).

**The 3-adic short-relation test, replayed.** If a signed relation with absolute coefficients \((1,1,2)\) holds, sign and relabel to write the three marks \(P-Q,P,P+Q\), with \(Q\) also a rational double. Set \(u=x(P)\), \(r=x(Q)/u\), \(k=D/u\). The valuation of \(r\) is even because it is a ratio of nonzero squares, and \(v_3(k)\ge1\). The chord formulas give the two end reports as \(x(P\pm Q)/u=(\Phi\pm J)/(1-r)^2\), where
\[
 \Phi=(1+r)(r-k^2),\quad J^2=4(1-k^2)r(r^2-k^2),\quad
 \Phi-(1-r)^2=r(3-k^2)-(1+k^2).
\]
If \(x(P)\) is the middle abscissa, the last difference vanishes, forcing \(v_3(r)=-1\). Otherwise the difference is \(\pm3J\). Squaring, its left valuation is zero if \(v_3(r)\ge0\), while its right valuation is at least two. If \(h=v_3(r)<0\), then \(h\le-2\), and the two valuations are \(2h+2\) and \(3h+2\), different again. The exceptional denominators \(r=1\) would give \(Q=\pm P\), incompatible with three nonzero marks. This reconstructs [Lemma 7.3 and its source](https://aixiv.online/pdf/2612.02222v1#page=19). The mod-2 formal group on the model \((x/4,y/8)\) gives the independent parity condition: each mark has formal parameter \(-2x/y=2\bmod4\), and parameter reduction to \(2\mathbb Z_2/4\mathbb Z_2\) is additive. Thus every relation has even coefficient sum. Primitivity and a max coefficient \(\le2\) leave only \((0,1,1)\) (impossible by distinct x) and \((1,1,2)\).

**A further marked 27 congruence.** Choose each root positive in the local sense \(1\bmod3\) (not an ordinary positivity requirement), and each ordinate as the product of the three chosen roots. For \(b=\min(3,2v_3(D))\), reduction modulo \(3^b\) of the integral Weierstrass equation gives the cusp \(y^2=x^3\). All marks lie on its smooth part. On that part \(t=-x/y\) is the additive parameter (including \(O\) at zero); smooth reduction of the Weierstrass group therefore sends any relation to \(\sum c_i t(P_i)=0\). Modulo \(3^b\) we have \(t(P_i)=-1/\sqrt{m+iS}\) with the chosen branch. Since \(3\mid S\), the binomial term of degree two is already \(0\bmod27\), and the higher terms vanish too. Hence
\[
 \sum_i c_i-\frac{S}{2m}(c_{+1}-c_{-1})\equiv0\pmod{3^b}.
\]
Swap the axes for the second relation. This proves coefficient-sum divisibility by 3 for normalized ordinates and, for example, rules out absolute coefficients \((0,1,3)\), beyond the max-two exclusion. The standard second difference \((1,-2,1)\) still passes the linear register, explaining why the chord valuation check is stronger than this finite readout.

All unit squares modulo 27 are exactly the nine classes \(1+3z\bmod27\); on \(1+3\mathbb Z/27\mathbb Z\), squaring permutes them via Hensel. In a primitive board the nine abscissa slots fill those nine classes **iff** \(\{v_3(S),v_3(D)\}=\{1,2\}\). Indeed after dividing differences by 3, the \(3\times3\) map is \(ui+vj\bmod9\). The sum of its nine characters at a primitive ninth root vanishes only if \(u\) or \(v\) is \(3\) or \(6\bmod9\), while that at a primitive cube root vanishes only if one shoulder is a unit mod 3. Those conditions are sufficient by first reading the unit shoulder mod 3. This is an exact criterion for the nine readings to be distinct locally, **not** a necessary condition for all nine integers to differ globally.

## Cubic Frobenius versus the three-odd-step Collatz branch

For the prior [nonabelian GRH test field](grh_overnight_deficit_only_nonabelian_handoff_20261209.md), \(f(X)=X^3-X-1\) has discriminant \(-23\). Over \(\mathbb F_3\), it has no roots since \(x^3=x\) there, so it gives \(\mathbb F_{27}\). If \(\alpha\) is one root, then \(\alpha^3=\alpha+1\); Frobenius rotates \(\alpha,\alpha+1,\alpha+2\) in exactly three steps. The norm of \(\alpha\) is \(1\) by the constant term. Thus \(\alpha^{13}=1\) and its order is exactly 13. Over \(\mathbb F_2\) the same cubic is irreducible, giving \(\mathbb F_8\) with \(\alpha\) of order exactly 7. This is an actual \((7,13)\) finite-field bridge to the earlier small-prime phase charts, not just a repeated numeral. The companion elliptic curve \(y^2=f(x)\) has \(j=-256\cdot27/23\), so \(v_3(j)=3\); it has no rational 2-torsion. In contrast the board curves \(E_D,E_S\) have full rational 2-torsion and \(j=64\cdot27\). The same \(3^3\) in a j-invariant does not identify their torsion representations.

For accelerated odd Collatz \(T(n)=(3n+1)/2^{v_2(3n+1)}\), the seed 27 gives \(27\to41\to31\to47\), with exponents \((1,2,1)\). This exact branch is \(n=27+32j\) and
\[
 T^3(n)=\frac{27n+23}{16}=47+54j.
\]
Indeed the valuations hold on that dyadic coset, and the condition that the third output be odd forces the coset from the displayed affine composition. The branch is constant mod 27, whereas cubic Frobenius acts bijectively on \(\mathbb F_{27}\). The constant 23 equals the absolute discriminant, but comes here from \(9+3\cdot2+2^3=23\); the other placements of the single exponent 2 yield 19 and 29. This coincidence alone supplies no intertwining map. An additive-group equivalence between \(\mathbb F_{27}\) and \(\mathbb Z/27\mathbb Z\) is impossible: their additive exponents are 3 and 27. What survives from the [Berggren 27-address tree](berggren_27_catalan_petersen_closure_20261208/README.md) is the use of all three levels of address data and the need to keep branch identity when a reduction erases it. The maps themselves are different: a reversible marked orbit, an affine branch that forgets low ternary digits, and a local formal-group congruence.

**Still needed for the reported nonexistence route:** a source specifying its auxiliary curve/family and the exact certified low Selmer-corank hypothesis, or a new argument eliminating all of the remaining marked-rank cases. The finite rank replay and the 3-adic exclusions do neither.
