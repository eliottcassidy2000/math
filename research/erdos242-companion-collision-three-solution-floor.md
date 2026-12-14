# At a companion collision the forced minus-phase row has at least three solutions

The [minus-phase construction](https://github.com/eliottcassidy2000/abstract-structures/commit/47cdee7ce4d4ab383f2867e0f17a58d875dc71b4) can prescribe every positive count when its row has no additional compulsory factors. A collision changes that spectrum. Let \(d\equiv3\bmod4\) be an odd prime and set \(r=2d+1\) (prime or composite). Let \(P>r\) be prime, \(P\equiv1\bmod840\), and \(P\equiv-1\bmod d,r\). At \(X=(P+r)/4\) there are **at least three different unordered decompositions** with first denominator \(X\). The bound is sharp: take \(d=131,r=263,P=498672721\), with \(X=124668246=2\cdot3\cdot131\cdot158611\).

## The three forced ratios

We have \(2d\mid X\) from the \(d\)-phase and the \(8\)-phase. Write \(N=PX\). A positive centered divisor ratio \(u/v=F/N\) with \(F\mid N^2\) gives the remaining denominators \(N(1+u/v)/r,\ N(1+v/u)/r\) exactly when \(u/v\equiv-1\bmod r\), as in the [row factorization](https://github.com/eliottcassidy2000/math/commit/9d1faba6ab707169931cfb3619736803634d3efb). Inversion exchanges them. In this phase the three choices are
\[
P,\qquad 2d,\qquad X/d^2.
\]
For the third, \(F=PX^2/d^2\) is an integer divisor of \(N^2\), and \(X\equiv-1/4\), \(d\equiv-1/2\bmod r\). None is the inverse of either of the others: \(P>d\), \(X<P\), and \(2X=d\) is impossible. The only potential equality is \(X/d^2=2d\), which would imply \(P=8d^3-2d-1\equiv2\bmod3\), excluded in the hard progression. This proves the lower bound **without factoring** \(X\). Removing the modulo-3 guard genuinely matters: \(d=239\) and \(P=109214873\) give \(X=2d^3\) and exactly two solutions at \(r=479\).

At the sharp hard-class example, the other denominators, in the same ratio order, are
\[
(117877610804327306968404,\ 236382713231124),\quad
(62168653455117366,\ 237284936851593),\quad
(1717468372931830134,\ 236415251626169).
\]
The [replay](https://github.com/eliottcassidy2000/math/blob/34c9e8de489916e5052d196719d4c37be857841f/04-computation/erdos242_collision_row_count_replay.js) checks the centered-box counts and the small-port alias contrast: the analogous bare forced factorizations at \(r=23,47\) give six and four decompositions, respectively, not three.

## Exact count families that retain the collision

For \(r=263,d=131\), take pairwise distinct primes \(q,\lambda,T,P\), all different from \(2,3,d\), with \(q\equiv1\) and \(\lambda\equiv-1\bmod r\), and
\[
 X=2\cdot3\cdot d\ q^a\lambda^e T,\qquad P\equiv-1\bmod r.
\]
The full row count is exactly
\[
 (2a+1)\begin{cases}
 (15e+6)/2 & e\text{ even},\\
 (15e+7)/2 & e\text{ odd}.
 \end{cases}
\]
Thus the core takes \(3,11,18,26,33,41,\ldots\), or \(3\) and \(11\bmod15\) in the respective progressions. This is an attainable family, not a classification of all possible collision counts.

Indeed \(T\equiv(-1)^e/12\bmod r\). Give \(2,d,3,T\) centered exponents \(i,j,w,z\in\{-1,0,1\}\); give \(P\) exponent \(x\in\{-1,0,1\}\), and give \(\lambda\) exponent \(y\in[-e,e]\). The centered congruence factors as
\[
 (-1)^{x+y+j+ez}2^{\,i-j-2z}3^{\,w-z}\equiv-1\bmod r .
\]
The two unsigned exponents are bounded in magnitude by 4 and 2. Write their rational monomial as \(A/B\) with coprime positive \(A,B\); then \(AB\le2^4 3^2=144\), hence \(A+B\le145<263\). The congruence therefore forces \(A=B=1\), i.e. \(i-j=2z,\ w=z\). These five marked configurations are three at \(z=0\) (where \(i=j\)) and one at each of \(z=\pm1\). The parity \(j+ez\) is odd in four and even in one if \(e\) is even; odd in two and even in three if \(e\) is odd. Combine with the parity of \(x+y\), multiply by the \(2a+1\) free \(q\)-reads and divide by two for inversion. The recurring count changes because two old factors are mandatory, not because the companion identity was discarded.

**Conditional infinitude retaining both selected minus phases.** Fix \(q=1579,\ \lambda=1051\). The arithmetic progression \(P=6683881+28940520\,k\) has \(P\equiv1\bmod840\) and \(P\equiv-1\bmod131,263\); its normalized cofactor before the private valuations is \(X/(2\cdot3\cdot131)=2126+9205k\). Choose \(k\) to force exactly \(q^a\lambda^e\) in that cofactor. At 2, 3 and 131 choose residues to keep the normalized cofactor a unit; \(P\) is already a unit there. At 5, 7 and 263 both required units are automatic from the two affine forms and the normalization. At \(q,\lambda\) with positive required exponents, the extra digit makes the normalized cofactor a unit and \(P\equiv-r\) is nonzero; if the exponent is zero one can simply avoid the two affine roots. After these finite restrictions the two affine forms \(P,T\) have no local obstruction: all remaining primes are greater than two and at most two roots are forbidden. Dickson makes both forms prime infinitely often. This does not control the exact count at the *other* row \(d=131\).

Archive mechanism: [the minus-phase centered box](https://github.com/eliottcassidy2000/abstract-structures/commit/47cdee7ce4d4ab383f2867e0f17a58d875dc71b4) supplies the inversion read, [marked parity layers](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/divisor-symmetry-unit-quotient/two-layer-supersaturation-and-phase-coverage.md) supply the two signs, and the [fixed-short ledger](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/fixed-fiber-ledger/README.md) keeps the compulsory coordinates instead of dropping them from the count.


## Paired control on the hard progression

At the same finite witness \(P=498672721\), the direct row \(d=131\) has **exactly one** decomposition: its denominator is \(124668213=3\cdot103\cdot313\cdot1289\), and enumerating the \(3^5\) centered coordinates including \(P\) gives two solutions before inversion. Thus the joint count is \((1,3)\), with both prime ports in the minus phase on the hard progression.

The simultaneous prescription also works at this fixed pair under Dickson. At \(d=131\), write \(X_d=3q_1^a\lambda_1^eT_1\), with \(q_1=787\equiv1\) and \(\lambda_1=523\equiv-1\bmod131\). The leftover residue is \(T_1\equiv(-1)^{e+1}/12\). For centered exponents \(w,z\) on \(3,T_1\), the unsigned factor is \(2^{-2z}3^{w-z}\). Its coprime numerator and denominator have product at most 36, so their sum is at most \(37<131\). The congruence forces \(w=z=0\). The familiar minus-phase core \(1,2,4,5,7,8,\ldots\) therefore survives the compulsory factor 3, giving every positive count after an odd multiplier. The companion has the independently parameterized \(3,11,18,26,\ldots\) core above.

The joint local check has only three affine forms \(P,T_1,T_2\). Require \(P\equiv1\bmod16,9\) to make the 2-adic and 3-adic forced exponents exact on both rows. Prescribe one more digit at 131 so \(P+263\) has exactly one factor 131. At 5 and 7 both \(131+1\) and \(263+1\) are units. At the two port primes the other row has a unit numerator except for the one just-normalized forced factor. The four private primes \(787,523,1579,1051\) are larger than the port difference and neither divide it nor either port, so forcing one row's private powers never gives a root in the other row. At the private primes choose the next digit for exact valuation (or avoid the unforced roots for exponent zero). At every other prime greater than three the three forms cannot exhaust the residue classes. This gives conditional independent control of both counts within the stated families; it does not assert that the companion list exhausts every possible full count.
