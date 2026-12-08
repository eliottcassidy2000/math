# 385, 49, and 11: a complete dyadic Pythagorean classification

This continues the [sevenfold chains](sevenfold_chains_complete_fan_divisor_grade_decomposition_20261208.md), [the owner-strip count](micro_macro_descent_atlas_20261205/FORTY-TWO-385-OWNER-STRIPS-AND-HISTORY.md), [the actual 55→385→2695 tower and level-11 readings](micro_macro_descent_atlas_20261205/LEVEL-11-FROBENIUS-AND-THE-FIFTY-FIVE-TOWER.md), the [Fano sevenfold extension](source_sink_fano_seven_divisors_20261201/README.md), and the [49 dyadic gadget](chanpak_7_23_49_four_state_20261201/README.md). The familiar lowercase \(s\) in the dyadic parameter is not the aliquot function.

## 1. The literal triangle, and why there are only two

Put \(H_s=1+3\cdot2^s\), \(s\ge0\). The same one-step operation is \(H\mapsto2H-1\). A primitive triangle is
\[
(385,1488,1537),\qquad 1537=4\cdot385-3=H_9,\qquad 385=H_7.
\]
Its two right-angle norm factors are
\[
1537-1488=49=7^2,\qquad 1537+1488=3025=(5\cdot11)^2.
\]
So 385 is the geometric mean of 49 and the square of the old level-11 label 55. The Euclid parameters are \(31,24\), from halving the sum and the difference of the coprime odd numbers 55 and 7. This is a literal geometric relationship among your three labels, not the false assertion that \(49^2+11^2=385^2\).

**Complete theorem.** The only positive right triangles with a leg and a strictly larger hypotenuse both on the \(H_s\) rail are \((7,24,25)\) and \((385,1488,1537)\), allowing scaled triangles in the search. The sibling rail \(1+5\cdot2^s\), which contains 11, has no such triangle at all.

For an odd coefficient \(c\), the squared other leg from positions \(s,s+j\), \(j\ge1\), is
\[
c\,2^{s+1}(2^j-1)\left(1+c\,2^{s-1}(2^j+1)\right).
\]
For \(s\ge2\), the bracket is odd, so a square requires \(s\) odd. For \(s\ge4\), the odd part modulo 8 is \(c,3c,7c\) for \(j=1,2,\ge3\). Thus at depth the three allowable coefficient classes \(c\bmod8\) are respectively \(1,3,7\); the class 5 has no step. For \(c=3\) the only possible depth spacing is \(j=2\). Write \(s=2t+1\); the square condition becomes \(y^2=1+15\cdot2^{2t}\). At \(t=0\), \(y=4\) gives \((7,24,25)\). For \(t\ge1\), the product of the consecutive integers \((y-1)/2,(y+1)/2\) is \(15\cdot2^{2t-2}\). Its odd member is in \(\{1,3,5,15\}\). The only suitable neighbor pairs whose odd part is 15 are \(5,6\) and \(15,16\); the power of two in 30 is odd, and 240 gives \(t=3\). This yields 385 and 1537.

For the remaining shallow \(c=3\) starts, the even leg 4 only gives hypotenuse 5, 7 only gives 25, \(s=2\) fails the binary valuation, and leg 25 gives only hypotenuses 65 and 313 by factoring \(25^2\); neither is on the rail. For \(c=5\) the shallow starts are \(6,11,21,41\); the respective first, second and fourth admit only hypotenuses \(10,61,841\), none on the rail, while \(s=2\) fails the valuation. All tests refer to positive legs.

## 2. The integer sequence atlas and a unique square-pyramidal landing

The nontrivial common sequence of all three labels is [A014311](https://oeis.org/A014311), exactly three binary ones. Their binary reads are \(1011,\ 110001,\ 110000001\). More precisely, the odd part of that sequence has two free addresses:
\[
H=1+2^b(1+2^d),\quad b,d\ge1 .
\]
The labels 49 and 385 share \(d=1\), and moving \(b\) three times connects them via \(49\to97\to193\to385\) on [A004119](https://oeis.org/A004119). The label 11 has \(d=2\), on the sibling \(1+5\cdot2^b\) rail: \(11\to21\to41\to81\). The numerical step from 11 hits the forbidden tournament height 21, and then re-enters actual heights at 41. The \(d=1\) rail's nontrivial **odd** squares are precisely 25 and 49 (the even start 4 is also a square), as in the archived four-state gadget. The sibling's only square is 81: for an odd square the two half-neighbors \((y\pm1)/2\) are consecutive, the odd member is 1 or 5, and the only pair with product \(5\cdot2^e\) is \(4,5\).

The consecutive window \(49,97,193,385\) also lies in [A281004](https://oeis.org/A281004): three digits equal to one in both binary and ternary. That does not mean the ternary digits are all zeros and ones: the ternary readings are \(1211,10121,21011,112021\). Eleven is \(102_3\) and fails this second test. For \(H_s\) the ternary test amounts exactly to two one-digits in \(2^s\), followed by the appended one. A finite exact base-conversion check at \(1\le s\le1000\) gives \(s=2,4,5,6,7,11,13,16,19,25\); the four-run is the only run of length at least three in that range. There is no claim about infinitude or exhaustion beyond it. In Zeckendorf form the three labels read \(8+3,\ 34+13+2,\ 377+8\) respectively, so the first and last share the marked 8, not the binary coordinate.

**A new uniqueness theorem.** \(385\) is the **only** square-pyramidal term of \(1+3\cdot2^s\) for \(s\ge0\); the sibling \(1+5\cdot2^s\) has none. Let \(P(n)=\sum_{j=1}^n j^2\) ([A000330](https://oeis.org/A000330)). Put \(m=n-1\); then
\[
6(P(n)-1)=m(2m^2+9m+13).
\]
If \(P(n)=1+c2^s\) with \(c\) fixed positive and odd, the right hand side is \(3c2^{s+1}\). When \(m\) is odd, it divides \(3c\). When \(m\) is even, the quadratic is odd and must divide \(3c\), bounding \(m\). This is a finite exact selector for **every** fixed odd coefficient. At \(c=3,5\) the quadratic is already bigger than \(3c\) for positive \(m\), so only odd divisors need checking. At \(c=3\) they are \(1,3,9\), and only \(m=9\) works (quadratic \(256\)). At \(c=5\) they are \(1,3,5,15\), and none works. In particular \(P(10)=385\) is forced on the same dyadic rail as 49, rather than just being one of many unfiltered matches.

## 3. One binary shell is literally the tournament staircase

For odd numbers \(H<2^N\) with exactly three one-digits, select their two nonzero bit positions \(1\le b<c\le N-1\). On the zero-based directed spine \(0\to1\to\cdots\to N-1\), send that pair to the chord \((b-1,c)\). This is a bijection onto all \(\binom{N-1}{2}\) nonspine comparisons. Freeze all other arrows transitive and reverse just this chord. The actual Hamiltonian path count is
\[
1+2^{c-b}.
\]
Indeed, between the chord ends an ordinary path stays forward, or uses the one backward arc and assigns each intermediate vertex independently to the before/after side of that arc, in increasing order. Vertices outside the chord interval form forced prefix and suffix. Moving the chord by one (adjoining a new source if a larger board is needed) changes the binary address by \(2H-1\), but the native count depends only on the chord span. So **a binary address and a tournament count are two different observables even in this exact bijection**. More generally a weight-\((k+1)\) odd shell uses \(k\) marked bit positions, indexing the \((k-1)\)-faces on \(N-1\) slots.

There is also a physical path-count realization of the two rails, distinct from that address encoding. Use the [terminal-interface formula](sevenfold_chains_complete_fan_divisor_grade_decomposition_20261208.md): for core rows and marked terminal contacts followed by \(s\ge1\) spacers, \(H=A+B2^s\). Core \([2,4,1]\) with contact mask 3 gives intercept 1 and slope 6 (core \(H=3\), overlap 2). Core \([8,17,11,2,13]\) with mask 9 gives intercept 1 and slope 20 (core \(H=9\), overlap 8). These values are obtained by the two-path partition sums; direct subset DP also checked the first eight orders on both rails. Each added spacer preserves the previous induced board and acts on its **actual height** by \(2H-1\). The first rail includes the 7-, 8-, 9-, 10-vertex witnesses at heights 49, 97, 193, 385; the sibling tail starts at 41 on seven vertices. This does not provide a move from 11 through 21. The older [sevenfold induced tower](micro_macro_descent_atlas_20261205/LEVEL-11-FROBENIUS-AND-THE-FIFTY-FIVE-TOWER.md) is a different chain, whose 385 lies between 55 and 2695.

## 4. Prime axes make a projective atlas of all triangles with a fixed odd leg

For a positive odd leg \(L=\prod p_i^{e_i}\), write
\[
h-b=L/\lambda,\qquad h+b=L\lambda,\qquad
\lambda=\prod p_i^{w_i}>1,\quad -e_i\le w_i\le e_i.
\]
Factoring \((h-b)(h+b)=L^2\) gives a bijection between positive right triangles of odd leg \(L\) and nonzero exponent-box addresses \(w\) modulo the simultaneous negation \(w\mapsto-w\). The gcd of the resulting triangle is \(\prod p_i^{e_i-|w_i|}\). Thus there are \((\prod_i(2e_i+1)-1)/2\) triangles including scaled ones, and \(2^{r-1}\) primitive ones when \(L\) has \(r\) distinct primes. The displayed readout also gives the elementary Lorentz norm identity \(h^2-b^2=L^2\); before enforcing the exponent box, the \(\lambda\) multiply and their log addresses add.

With \(L=385\), the address box is \(\{-1,0,1\}^3\), the 13 antipodal points of \(\mathrm{PG}(2,3)\). Their support sizes give exactly \(3,6,4\) triangles. The four primitive triples have remaining legs/hypotenuses \((74112,74113),(2952,2977),(1488,1537),(552,673)\). The three two-prime scales include
\((385,180,425)=5(77,36,85)\), \((385,336,511)=7(55,48,73)\), and \((385,132,407)=11(35,12,37)\). The last lands on the old digit-cube destination 407, by scaling the 35-leg triangle, not by a digit-cube iteration.

Two growth laws are exact. Adding a **new prime** to a squarefree leg gives the old projective points plus one new affine chart of \(3^r\) points (normalize its latest coordinate to 1). Repeating a prime instead extends just its pair of boundary slabs. For \(385\to2695=7\cdot385\) this gives \(13\to22=13+9\) triangle addresses, because the 7-coordinate expands from \([-1,1]\) to \([-2,2]\). Every old triangle persists after scaling by 7, becoming imprimitive; four new boundary corners are primitive. This is the exact distinction between the squarefree and \(p^2qr\) templates. Addition in the displayed projective chart is over \(\mathbf F_3\); actual rational scales multiply without an order-three return. Moving between those operations requires remembering the exponent carry, just as in the two binary sheets.

## 5. The geometric 49/385/11 coincidence has a complete Pell spine

The archived projective-spread proposal on \(\mathrm{PG}(3,q)\) gives \(q^2\) affine lines per owner and \(q^3+q(q-1)\) intersecting pairs between two owners. There are \(q^3\) meetings over affine points and \(q^2-q\) shared directions at infinity (exclude both owner lines in the infinity plane). This count is a property of the specified spread model, not a Moore assumption forced by degree alone. At \(q=7\) it gives **49 lines per owner and 385 meetings**. Dividing by the direction scale \(q\) gives \(q^2+q-1=55=\binom{11}{2}\).

In fact, matching the normalized meeting count to the tournament arc budget \(\binom a2\) is a completely classified Pell problem:
\[
(2a-1)^2-2(2q+1)^2=-9.
\]
Modulo 3 both quantities on the left before squaring are divisible by 3, so \(2a-1+ (2q+1)\sqrt2=3(U+V\sqrt2)\) where \(U^2-2V^2=-1\). All positive solutions are \(U+V\sqrt2=(1+\sqrt2)(3+2\sqrt2)^k\), \(k\ge0\). For a short descent proof, when \(V\ge3\) the ratio \(4/3<U/V<3/2\) makes multiplication by \(3-2\sqrt2\) strictly reduce positive \(V\), and \(V=2\) is impossible. This gives \((q,a)=(1,2),(7,11),(43,62),(253,359),\ldots\). Actual finite fields require \(q\) to be a prime power; Pell alone does not guarantee that.

Now the square-pyramidal number through \(a-1\) is \(\binom a2(2a-1)/3\). On the Pell spine it agrees with the unnormalized meeting count \(q\binom a2\) iff \(3q=2a-1\). Substitution gives \((q-1)(q-7)=0\). **So 7 is the unique nontrivial order at which the owner meeting count, the triangular tournament budget, and the corresponding square pyramid all agree.** Neither this coincidence nor the 49-site count asserts that the hypothetical Moore completion exists.

These are three distinct recursive operations with proved interfaces: move marked binary positions for the dyadic spine, extend the prime exponent box for the Pythagorean atlas, and apply a Pell unit to keep the incidence/triangular relation. The classifications show exactly where their paths meet and where a translation fails. The source and OEIS search establishes these named families and exact intersections; it cannot be exhaustive over all conceivable sequences containing a finite triple.
