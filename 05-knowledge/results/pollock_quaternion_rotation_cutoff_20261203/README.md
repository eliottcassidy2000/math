# Rotationally compressed quaternion walk: seven octahedral numbers above exp(8,926,520)

**Result.** Every integer \(N>\exp(8{,}926{,}520)\) is a sum of seven positive octahedral numbers. This refines [Brady](https://arxiv.org/abs/1509.04316) and the [previous sieve-through-17 certificate](../seventeen_octahedral_sieved_simplex_and_tournaments_20261203/). The new ingredients are an exact rotation quotient, a positive comparison vector certifying all walk lengths, and use of the full second-moment lower bound on the usable quaternions. The gap down to the finite computational certificate remains open.

## 1. Rational model and rotation quotient

Put \(r=83\cdot91\cdot99\). Brady's graph vertices are proper integral Hurwitz quaternions of norm \(r\) up to right units. At each prime power \(m=9,7,11,13,83\), realize the quaternion ring as two-by-two matrices over \(\mathbb Z/m\) via
\[
 i\mapsto\begin{pmatrix}0&1\\-1&0\end{pmatrix},\qquad
 j\mapsto\begin{pmatrix}a&b\\b&-a\end{pmatrix},\qquad
 a^2+b^2=-1,\quad k=ij.
\]
The four basis matrices are independent since the modulus is odd and \(a^2+b^2\) is a unit. Properness and determinant \(r\) give local Smith exponents \(0,v_p(r)\); the column image modulo \(m\) is a single free projective line. If two norm-\(r\) quaternions have the same image lines, \(\overline{R_1}R_2\) vanishes modulo every \(m\). Their quotient is integral (the denominator \(r\) is odd) and has norm one. Thus the map from right-unit classes into the product of projective lines is injective. The class count in Brady's proof of Lemma 8 equals \(\prod_{p^a\Vert r}p^{a-1}(p+1)=1{,}354{,}752\), the size of that product, so it is bijective. The six norm-5 generators act by left multiplication on the lines. They are invertible there.

The designated 192 good vertices are the images of the signed coordinate permutations of Brady's four displayed representatives. Use directed states \((v,e)\), where \(e\) is the excluded next generator; a step labelled \(f\ne e\) takes the walker to \((fv,f^{-1})\). Conjugation by \(1+i\) and \(1+j\) gives two quarter turns. On column lines these are the corresponding left multiplications because the right multiplier is invertible at all the odd moduli in \(r\). They permute the six steps and preserve the good set. The [full verification](rotate.js) checks both equivariances and the generator inverses throughout the graph, and finds **338,688 orbits** on the **8,128,512** directed states. This is an exact quotient of the killed nonbacktracking walk, not a random sample.

## 2. A finite comparison vector for every length

Let \(P\) average the five allowed transitions, killing at the good set; good states carry zero. With \(D=2^{49}\) start at \(w_0=D\) on all other states and iterate \(w_{j+1}=\lceil Pw_j\rceil\). Monotonicity and \(w_1\le w_0\) give \(w_{j+1}\le w_j\). After 100 layers the minimum of \(w_{100}\) on the bad states is \(439918779264923\), and
\[
 q=\frac{\max_{\rm bad}\lceil D w_{100}/w_{99}\rceil}{D}
   =\frac{562870572103625}{562949953421312}.
\]
Therefore \(Pw_{99}\le q w_{99}\) and, by positivity, the survival probability at any length \(s\) is at most \(Dq^s/439918779264923\). The one-step updates are exact in JavaScript: the numerator is an integer below \(2^{52}\); after division by five, every noninteger is at least \(1/5\) away from the next integer, larger than the rounding error at this magnitude. The ratio computation uses integer BigInt division.

An unrestricted initial move has the same survival probability as the average of the six excluded-first-move experiments. Its total word count is \((6/5)5^s\). The union bound over \(1{,}354{,}560\) bad vertices, \(5^s<5M^{1/2+\tau}\), and \(-\log_5 q>8762/10^8=\gamma\) therefore bound the number of nontourist words by
\[
 B\le 10{,}500{,}000\,M^{(1-\gamma)(1/2+\tau)}.
\]
Here the factor after rounding the scale was \(40{,}636{,}800\) in the previous certificate. The graph replay verifies the weights, and [cutoff.py](cutoff.py) checks the logarithm and constant inequalities using only integers and rational bounds.

## 3. Compare the two terms directly in Brady's second-moment test

The previous divisor-simplex estimate extends to the primes through 239. In the notation of the sieve-through-17 note, \(G_8<0.00836\), \(G_4<0.6084\), and \(\log 4+(128/3)\beta/\alpha<12{,}500\). Thus its first two terms use these local factors and \(\log M+12{,}500\); the third term stays unchanged. Keep \(\epsilon=1/6000000\), \(C=12\epsilon/(11(22/7))\), and set \(\tau=1/27600\). At least one of the two ternary candidates has \(t(M)\ge CM^{1/2-\epsilon}\), exactly as in the older proof.

Write \(b=B_{\rm upper}/(CM^{1/2-\epsilon})\), and \(a_i=96S_{i,\rm upper}/(CM^{1/2-\epsilon})\) for the three divisor estimates. Brady's Lemma 9 gives at least \(t^2/(2t+96S)\) usable quaternions. Instead of imposing separate bounds \(96S<t\) and \(B<t/3\), it is enough to check
\[
 2b+b a_1+b a_2+b a_3 < 1.
\]
At \(L_0=\log M=5{,}951{,}000\), outward bounds for the four logarithms are \(-10,-0.36,-1.26,-100\); their exponentials sum to less than one. Each summand decreases thereafter. This guarantees a usable quaternion with tourist conjugate and hence the primitive ternary representation, by Brady's Lemmas 7 and 9. The [older scale and positivity argument](../pollock_seven_brady_divisor_simplex_20261203/) still applies with \(3L_0/2+20=8{,}926{,}520\). The replay also rechecks that scale window and the five residue classes.

The predecessor's replay in this commit corrects two numerical checks to use its displayed logarithm shift 2,200. Both inequalities still pass and its result is unchanged.
