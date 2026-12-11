# The 16-digit Collatz fork is exactly a guarded rational-base address

December 11, 2026. Start from [the exact 43/86 first-return fork](riemann_collatz_16_visible_all_ties_fibonacci_fork_20261211.md) and [the nonstationary repetition bound](slack_seminar_collatz_nonstationary_repetition_complexity_barrier_20261211.md). A single affine change turns the whole recurrent fork into the no-adjacent-ones language in base \(\beta=3^{43}/2^{90}\), simultaneously in \(\mathbb R\) and \(\mathbb Q_3\). There is an exact test for when the two readings agree, and a rational-point complexity obstruction. This is not a proof that no aperiodic rational point occurs in the 3-adic address set.

## Normal form: zero or one followed by zero

The affine inverse compositions of the two return words at the fork have the form
\[
 L_0(x)=\beta x+A,\qquad L_1(x)=\beta^2x+B
\]
with rational \(A,B\): their lengths and costs are respectively \(43,90\) and \(86,180\). Set \(R=A/(1-\beta)\), \(\gamma=B-(1+\beta)A\). The fixed point \(R\) belongs to the retained fork cylinder, and \(L_1(R)-R=\gamma\). These are in the two different prescribed first-lift subcylinders, so \(\gamma\ne0\) and \(v_3(\gamma)=15\). The coordinate \(z=(x-R)/\gamma\) therefore gives a literal affine bijection from the retained fork ball to \(\mathbb Z_3\). In this *same rational coordinate* the maps are
\[
 z\mapsto\beta z,\qquad z\mapsto\beta^2z+1.
\]
In lowest-to-highest digit order they are exactly the two blocks \(0\) and \(10\). Thus the recurrent addresses are
\[
 z_3=\sum_{n\ge0}\epsilon_n\beta^n,\qquad
 \epsilon_n\in\{0,1\},\qquad \epsilon_n\epsilon_{n+1}=0 .
\]
Every word in this language has a unique tiling by the two blocks and a unique 3-adic value (a first different digit is a unit times a power of \(\beta\)). The same series in \(\mathbb R\) also converges, defining \(z_\infty\). The integer seed question on the fork becomes the intersection of this 3-adic guarded address set with the one fixed rational affine lattice \(\{(x-R)/\gamma:x\in\mathbb Z_{>0}\}\); earlier tight paths give rational affine pullbacks of this test.

## Common rational readings are exactly the eventually periodic words

If the word is eventually periodic, summing its geometric tail gives a rational value in both topologies. Conversely, suppose \(z_3,z_\infty\) are the same rational number \(a/b\), with \(3\nmid b\). Peel off one **individual binary digit** at a time, using \(z_{\rm next}=(z-\epsilon)2^{90}/3^{43}\). Since the next tail is 3-adically integral, \(3^{43}\mid a-b\epsilon\). Thus every peeled rational has the same fixed denominator bound \(b\), not a growing one. Since they are also the real tails, they all lie in the bounded interval \([0,1/(1-\beta)]\). There are only finitely many such rationals of denominator dividing \(b\). The next digit is unique modulo \(3^{43}\), so recurrence of a tail makes the word eventually periodic. This shows that the missing bridge for a genuinely nonperiodic address is exactly *agreement of the two readings*, not lack of convergence in either topology separately.

## Low-complexity rational points, even without assuming real agreement

Suppose merely that \(z_3\) is rational. Put \(a_0=3^{43},b_0=2^{90}\) and \(\delta=\log b_0/\log a_0-1\). If two length-\(n\) factors of the binary word match at \(i<j\), repeat the block from \(i\) to \(j\) after retaining the prefix up to \(i\). This produces an eventually periodic binary word agreeing through \(j+n\) digits. The periodic word need not satisfy the nonadjacency rule for this approximation argument; it still has digits 0 and 1, a well-defined rational and a bounded real value. The resulting rational denominator is at most \(b_0^{j}\), by the geometric-tail formula. If it differs from \(z_3\), the numerator of the difference is a nonzero integer divisible by \(a_0^{j+n}\). Its absolute size is at most a constant depending on the fixed \(z_3\) times \(b_0^j\), since the real value of the approximant is bounded by \(1/(1-\beta)\). Hence \(n\le\delta j+O_{z_3}(1)\).

If the rational approximant instead equals \(z_3\), uniqueness of the binary expansion proves the original word was already eventually periodic. Thus any **aperiodic rational point** of the guarded fork has
\[
 \liminf_{n\to\infty}\frac{p_\epsilon(n)}n\ge\frac1\delta
     =3.1196318\ldots
\]
by applying the preceding inequality to the first repetition among \(p_\epsilon(n)+1\) starting positions. This is a rational-point statement for the actual fork, not just for paths from positive integers. The general proof works unchanged for a rational contraction \(a_0/b_0\) with \(a_0\) a power of a prime and coprime to \(b_0\), and a bounded digit alphabet injective modulo that prime. The unresolved case comprises sufficiently complex aperiodic words whose 3-adic value is rational but differs from their real reading.
