# Two-rail arithmetic: Fibonacci and Frobenius, the exponential limit, and a ternary tree of cuts

## 1. The Fibonacci and Frobenius clocks differ by a single *actual* bit

Use the [signed golden-frieze](../signed_golden_frieze_cover_20261205/README.md) matrix and the [level-11 Frobenius calculation](LEVEL-11-FROBENIUS-AND-THE-FIFTY-FIVE-TOWER.md):
\[
Q=\begin{pmatrix}0&1\\1&1\end{pmatrix},\qquad
G=\begin{pmatrix}0&-7\\1&-2\end{pmatrix}.
\]
Here \(G\) represents arithmetic Frobenius at 7 after a choice of bases on the 11- and 31-torsion of the [level-11 curve](https://www.lmfdb.org/EllipticCurve/Q/11/a/3): each single-prime characteristic polynomial \(z^2+2z+7\) has distinct roots. The underlying quadratic clocks are \((1+\sqrt5)/2\) and \(-1+\sqrt{-6}\). They are not isomorphic over \(\mathbb Q\): the first quadratic algebra is real and the second imaginary.

Over modulus \(341=11\cdot31\), however, there is a direct conjugacy. Since \((2Q-I)^2=5I\) and
\[
5\cdot56^2+6=46\cdot341,\qquad
K=55I-112Q=\begin{pmatrix}55&-112\\-112&-57\end{pmatrix},
\]
we have \((K+I)^2=-6I\bmod341\). The indicated 55, 56, 57 and 112 coexist as entries and the centered scalar; they are not just a list of matching numbers. Indeed \(K\) commutes with \(Q\) and has the prescribed trace and determinant modulo 341. The explicit matrix \(P=\left(\begin{smallmatrix}1&55\\0&-112\end{smallmatrix}\right)\) has invertible determinant modulo 341 and satisfies \(PG=KP\bmod341\).

Moreover **55 is selected by a minimality test**. Every matrix commuting with the cyclic matrix \(Q\) is \(aI+bQ\). Trace \(-2\) forces \(b=-2(a+1)\), so determinant 7 is equivalent to \(5(a+1)^2=-6\bmod341\). The roots of the latter in \([0,340]\), read as \(a+1\), are 56, 87, 254, 285: modulo 11 they are \(\pm1\), and modulo 31 they are \(\pm6\). Thus the four possible \(a\)'s are 55, 86, 253, 284, with 55 smallest. This selects an arithmetic chart, not a Moore graph.

Inside this chart put
\[
J=\begin{pmatrix}67&176\\176&243\end{pmatrix}\pmod{341}.
\]
It is \(I\bmod11\) and \(Q^{15}\bmod31\), and \(J^2=I\), \(JQ=QJ\). Directly \(K=196QJ\bmod341\), hence
\[
K^m=196^m Q^m J^{m\bmod2}.
\]
**Even samples share the Fibonacci projective clock; odd samples carry one extra CRT bit.** In particular \(K^2=224Q^2\). No choice of a different common Fibonacci exponent can remove the odd bit, even with separate scalar factors and conjugacies modulo the two primes. The determinant square class forces the exponent odd modulo 11 and even modulo 31: \(\det Q=-1\) is nonsquare at both; \(7\) is nonsquare at 11 but square at 31. This clarifies what the earlier doubling modulo both primes did and did not preserve. At the square-class level it is the compatibility \((-6/p)=(-1/p)(2/p)(3/p)\): at 11 and 31 the signs of 2 and 3 exchange values while the \(-1\) sign stays negative. For \(p,q\) distinct odd primes the quadratic reciprocity twist is exactly the extra AND bit (both \(3\bmod4\)), not a free choice of signs for every pair.

## 2. The discrete and continuous rules are one quadratic grammar

In \(A_\delta=\mathbb R[u]/(u^2-\delta)\), store an even and an odd rail \(a+bu\). Conjugation negates the second rail, and the immutable recursion is
\[
(a,b)(c,d)=(ac+\delta bd,\ ad+bc),\qquad
N(a,b)=a^2-\delta b^2.
\]
For Fibonacci, \(\varphi=(1+\sqrt5)/2\), and
\[
(1+\sqrt5)^h=2^{h-1}(L_h+\sqrt5\,F_h).
\]
For the level-11 prime-seven operator, replace \(1+\sqrt5\) by \(-1+\sqrt{-6}\) and retain trace and anti-trace; for example its cubic gives \(17-3\sqrt{-6}\) with trace 34. On the unweighted two-state board \(\delta=1\), \((1+u)^h=2^{h-1}(1+u)\) for \(h\ge1\): each parity has half the \(2^h\) Boolean choices. This is the quadratic, parity-resolved version of the [optional-site binomial ledger](../marked_simplex_rotation_20261203/RADIX.md), not an assertion of independence for arbitrary tournament switches.

For mesh \(1/h\), the [Roman–Rota umbral](https://doi.org/10.1016/0001-8708%2878%2990087-7) coefficient substitution is exact:
\[
(1+tu/h)^h=\sum_k \frac{(h)_{\underline{k}}}{h^k}\frac{t^k u^k}{k!}
\longrightarrow e^{tu}.
\]
The even/odd rails become \(\cos t,\sin t\) at \(\delta=-1\), \(\cosh t,\sinh t\) at \(\delta=1\), and \(1,t\) at \(\delta=0\). The norm before the limit is \((1-\delta t^2/h^2)^h\), tending to 1. At the scalar evaluation \(u=1\) the same construction gives \(e^t\); at \(u=-1\) it gives \(e^{-t}\). Thus \(2^h\) and \(e^t\) are fixed-weight and refining-mesh regimes of the same expansion, not rival bases.

One can see exactly where addition becomes multiplication. For the Cayley parameter \(x\), put \(C_\delta(x)=(1+xu)/(1-xu)\). Then
\[
C_\delta(x)C_\delta(y)=C_\delta\left(\frac{x+y}{1+\delta xy}\right)
\]
where defined. The numerator adds and the denominator records the multiplicative interaction. In the parabolic limit \(\delta=0\) it is addition. For \(\delta=-1\) the two rails and normalization are \((1-x^2,2x,1+x^2)\), producing the Pythagorean legs on rational inputs. The full squared norm is the hypotenuse squared; the individual rails are not independent operations. This also specializes the earlier [tournament Cayley charges and exact cuts](../session37_statistics_parity_cuts_20261023/arithmetic/ARITHMETIC_CUT_COMPLETION.md).

## 3. The Dedekind cut carries two terminal sheets on one ternary tree

For a cut coordinate \(x\in(0,1)\), split at \(1/3\) and \(1/2\). The branches, as maps from the original open interval, are
\[
L(t)=\frac{t}{1+2t},\qquad M(t)=\frac1{2+t},\qquad R(t)=\frac1{2-t}.
\]
They give the left, middle and right open intervals in this nonuniform division (middle reverses the coordinate). Work recursively inside the selected interval, always using the local chart. For a rational label \(t=n/m\) in lowest terms, the inverse lowers \(m\) strictly unless at a separator: it is the ordinary [Berggren descent](https://kconrad.math.uconn.edu/blurbs/linmultialg/descentPythag.pdf) extended to retain the odd/odd sheet. The matrices modulo 2 are identity or coordinate swap, so they preserve the condition “both odd.” Opposite parity terminates at \(1/2\); odd/odd terminates at \(1/3\). The two terminal types at every finite address therefore exhaust the rational cuts. For irrational cuts the nested intervals shrink to a point: endpoints of a chart are unimodular neighbors with positive denominators \(b,d\), and the dividers have denominators \(2b+d,b+d\). Each subdivision grows the denominator sum along the chosen interval, while the length is the reciprocal of the endpoint denominator product.

Now the involution \(S(t)=(1-t)/(1+t)\) swaps the cosine and sine legs of the Pythagorean chart. **It exchanges the two terminal sheets and obeys**
\[
SLS=R,\qquad SMS=M,\qquad SRS=L .
\]
This is an exact global relabeling of the word, not separate local leg swaps. A word and its image give the same unordered triangle with exchanged normalized leg coordinates. The only irrational address fixed by the swap is the all-middle address, with limit \(\sqrt2-1\). The middle generator has eigenvalues \(1\pm\sqrt2\), the Pell counterpart of the golden transfer matrix. Starting at \(1/2\), the three children produce \((15,8,17)\), \((21,20,29)\), \((5,12,13)\), respectively. The all-middle finite branch gives **exactly** the primitive triangles with consecutive legs: moving \((m,n)\) to \((2m+n,m)\) negates \(m^2-2mn-n^2\); the root has absolute value one. Conversely when \(m\ge3\), a value of absolute size one requires \(1/3<n/m<1/2\), since to the left the magnitude is at least \(2m^2/9\) and to the right at least \(m^2/4\). Descend in the middle interval to the root. The all-right finite branch keeps \(m-n=1\), putting the old near-hypotenuse \(7,21\) cases at \(R^2,R^9\). Thus odd leg 21 has one realization on each of two distinct canonical rays, \(M\) and \(R^9\). This joins the [earlier Berggren/absorber action](../square_sum_berggren_absorber_bijection_20261019.md) without mistaking a graph edge or a path total for a leg.

## 4. What counts as a bit, and what cannot be read by any finite-state rule

The sign of a nonzero real and the square status of a nonzero residue are multiplicative characters, with separate zero states. Even/odd gives a grading, with odd times odd contributing to even. Rationality, algebraic degree and transcendence, on the other hand, are unchanged under rational Möbius coordinate changes but not compositional from a pair of type labels under addition or multiplication. For instance two quadratic irrationals can multiply to a rational or an irrational. “Real” is not opposite to “transcendental.” Rational, algebraic irrational and transcendental cuts all meet every open chart; use small rational translations and rescalings of e.g. \(\sqrt2,e\). So no finite cut prefix reads that arithmetic type.

There is a **strictly stronger impossibility** for the ternary cut code: no deterministic finite-state parity automaton can label all algebraic irrational cuts correctly against the transcendental ones, even after reading the infinite word. It is not enough to say that every finite prefix is ambiguous, since some infinite-word tests can resolve finite-prefix ambiguities.

1. An eventually periodic word has a periodic Möbius tail. Its cut value at that tail is fixed by the period matrix, which is nonidentity because its interval is proper. A fixed point solves a rational equation of degree at most two; undoing the prefix does not raise algebraic degree. Thus the cut \(\sqrt[3]2-1\) supplies a non-eventually-periodic algebraic irrational word.
2. The set of complete infinite codes for algebraic irrational cuts is countable. Invalid infinite words represent only rational subdivision endpoints (every internal rational terminates), each with at most two one-sided addresses. Thus an automaton recognizing the arithmetic type on valid irrational codes would accept only countably many words, even allowing arbitrary behavior on invalid ones.
3. Any countable language accepted by a deterministic parity automaton contains only eventually periodic words. In an accepting nonperiodic run, discard an initial segment and choose a recurrent state of least recurrent priority (even in the minimum convention). The consecutive first-return words to this state cannot all agree. Two different such words are prefix-free because the automaton is deterministic and each is a first return. All infinite sequences formed by independently concatenating either return word are distinct and accepted: they revisit the winning priority and never a smaller one. This contradicts countability.

Thus two very different things can be called “one bit.” The Frobenius correction \(J\) is an actual composable parity bit, and the two rational terminal sheets in the cut tree are an exact swap. Transcendence can be encoded as a property of the completed cut and transported by every branch, but cannot be recovered by that kind of finite-state bit reader.