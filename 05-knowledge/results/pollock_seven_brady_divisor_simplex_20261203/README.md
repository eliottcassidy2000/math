# Seven octahedral numbers above exp(9,187,520)

**Theorem.** Each integer \(N>\exp(9{,}187{,}520)\) is a sum of seven positive octahedral numbers \(O(x)=(2x^3+x)/3\). This is a quantitative refinement of [Brady, arXiv:1509.04316v2](https://arxiv.org/abs/1509.04316), whose explicit threshold is \(\exp(10^7)\). The proof imports Brady's quaternion graph certificate and divisor estimates; it does not assert a new proof of those inputs. It does not close the gap to the finite seven-term certificate.

## 1. Replace a divisor box by a simplex

Let \(d_k\) count ordered \(k\)-tuples of positive integers with product \(n\). For \(X\ge1\), with \(u=\log X\),
\[
 \sum_{n\le X}\frac{d_k(n)}{n}
 \ \le\ \sum_{j=0}^k {k\choose j}\frac{u^j}{j!}
 \ \le\ \frac{(u+k)^k}{k!}.
\]
Indeed the measure \(\sum_{n\ge1}n^{-1}\delta_{\log n}\) has cumulative mass at most \(1+u\) on \([0,u]\). Convolution preserves this cumulative order on nonnegative measures: convolve both sides against a nonnegative measure by integrating the cumulative inequality, and iterate. The comparison measure is an atom at 0 plus Lebesgue measure, whose \(k\)-fold convolution gives the middle expression. For the final inequality use \(k!/j!\le k^{k-j}\).

In Brady's proof of Lemma 17, after extracting \(h=\gcd(f,4M/g)_{[1/2]}\), the displayed harmonic sums on page 27 have coefficients \(d(f')^2 2^{\omega(f')}\) and \(d(f')^2\), respectively, where \(d\) is the divisor-count function. These are pointwise bounded by \(d_8(f')\) and \(d_4(f')\): \(d^2\le d_4\) by prime powers, and the convolution \(d_4*d_4\) is at least \(2d_4\) at every nontrivial prime power. The upper bound on \(f'\) is \((4M/g)^{3/16}\), so in the first and second estimates replace the box bound
\[
  (3/16)^k(\log M+7)^k
\quad\text{by}\quad
  (3/16)^k(\log M+50)^k/k!
\]
for \(k=8,4\). The latter follows since \(\log4+(16/3)k<50\). All other logarithm factors in the first two terms are bounded by \(\log M+50\). The third term is unchanged.

Keeping the first two prefactors \(2^{23}\sqrt6/3^5<e^{11.35}\), \(2^{71}\sqrt6/3^{18}<e^{30.34}\) from the displayed inequality on page 28, and using Brady's bounds \(F_1(4M)\le e^{62}M^{10^{-6}}\), \(F_2(4M)\le e^{46}M^{10^{-6}}\), gives
\[
 S\ \le\
 \left(\frac{e^{73.35}(\log M+50)^9}{8!}
       +\frac{e^{76.34}(\log M+50)^8}{4!}\right)
 M^{1/2-\tau+10^{-6}}
  +e^{13667}(\log M+12)^6 M^{1/2-1/160}.
\]
Here \(S,M,\tau\) are in the setting of Lemma 17; \(M\) in this note is the quaternion norm, denoted \(rm\) in the proof of Brady's Theorem 4 and \(m\) in Lemma 17. The factors \(8!\) and \(4!\) come from the product constraint, not a stronger class-number theorem.

## 2. Lower the two-candidate ternary threshold

Take
\[
 L_0=6{,}125{,}000,\qquad
 \tau=1/26423,\qquad \epsilon=1/6000000,
 \qquad C=\frac{12\epsilon}{11(22/7)}.
\]
We prove Brady's Theorem 4 with \(e^{L_0}\) in place of \(e^{6.6\cdot10^6}\). Thus for \(m,m'>e^{L_0}\), both congruent to \(\pm2\bmod5\), with \(m\equiv3\bmod4\), \(m'\equiv2\bmod4\), at least one is represented primitively by \(83x^2+91y^2+99z^2\).

Set \(r=83\cdot91\cdot99\). The two candidate norms have different squarefree parts (their valuations at 2 are 0 and 1) and neither is 0 modulo 4 nor 7 modulo 8. Brady's Lemma 10 supplies at least one candidate \(M\in\{rm,rm'\}\) with
\[
 t(M)\ge C M^{1/2-\epsilon}.
\]
To check the product in Lemma 10: for \(p>300000\) the local factor is 1, because \(2\epsilon\log p\ge1/(p-1)\). For odd primes at most 300000,
\[
 -\log\min(1,p^{2\epsilon}(1-1/p))
 \le \max\left(0,\frac1p+\frac1{2p(p-1)}
                         -2\epsilon(0.69)\lfloor\log_2 p\rfloor\right).
\]
A rational sieve sum, rounded upward per prime, is at most \(2.338236761783<2.34<\log11\). The term \(1/(2p(p-1))\) bounds the tail after the first term of \(-\log(1-1/p)\).

Choose \(s\) with \(M^{1/2+\tau}\le5^s<5M^{1/2+\tau}\). Write \(L=\log M\). The ratio of Brady's Lemma 8 upper bound for nontourists to \(CM^{1/2-\epsilon}/3\) has logarithm at most
\[
 \log(15\cdot8127360/C)
 +\left[(1-1/11422)(1/2+\tau)-1/2+\epsilon\right]L.
\]
It is decreasing; at \(L_0\) it is less than \(-0.03\). The three log ratios of the individual terms in our estimate of \(S\) to \(CM^{1/2-\epsilon}/96\) are decreasing on \(L\ge L_0\): their derivatives are respectively \(9/(L+50)-\eta\), \(8/(L+50)-\eta\), \(6/(L+12)-(1/160-\epsilon)\), with \(\eta=\tau-\epsilon-10^{-6}\). At \(L_0\) they are less than \(-0.03,-5,-10\), respectively, and \(e^{-0.03}+e^{-5}+e^{-10}<1\). The exact rational log enclosures are in [replay.py](replay.py).

Therefore \(96S<t(M)\), and fewer than \(t(M)/3\) norm-\(5^s\) quaternions are nontourists. The chosen \(M\) is prime to 5 and \(-M\) is a square mod 5. Hensel lifting supplies an \(\ell\) with \(5^s\Vert\ell^2+M\). Lemma 9 now gives at least \(t(M)/3\) usable quaternions; at least one has tourist conjugate (conjugation is a bijection on the standard-form quaternions). Brady's Lemma 7 yields the required primitive representation. Also \(M^\tau>8\sqrt3/3\), as required by Lemmas 9 and 17.

## 3. Restore seven positive octahedral indices

For \(\log N>3L_0/2+20\), use the scale interval from Brady's Section 5:
\[
 N^{1/3}/174<T\le N^{1/3}/172,\qquad
 T=2^a3^b\equiv t\pmod5,\quad t\in\{1,-1\}.
\]
Either \(t\) is possible. Start at the largest power of 2 in the desired residue class not exceeding the upper limit. Multiplication by \(3^{212}/2^{336}\) leaves that residue fixed and increases the scale by a factor strictly between \(1.008\) and \(174/172\). At most 400 steps reach the window since \(1.008^{400}>16\). The original dyadic exponent exceeds \(336\cdot400\), so these operations leave nonnegative exponents. Furthermore \(T^2>e^{L_0}\).

Put \(B=2O(83T)+2O(91T)+2O(99T)=3060876T^3+182T\). Since \(B\equiv3t\bmod5\), one can choose \(t\) and a port value class \(w\in\{1,-1\}\bmod5\) with \(N-3t-w\equiv 4t(\pm2)\bmod5\); the replay checks the five residues of \(N\). Hold these choices fixed. Choose two ports \(u_2,u_3\) with
\[
 O(u_i)\equiv w\pmod5,\qquad
 O(u_i)\equiv N-B-4Ti\pmod {16T}\quad(i=2,3).
\]
For the second congruence there is a solution class modulo \(48T\): use the odd divided difference at 2 and at 3 lift within a fixed class modulo 3, using \((O(u)-O(v))/(u-v)=(1+2(u^2+uv+v^2))/3\). If \(3\nmid T\) the extra factor of 3 can be prescribed arbitrarily. For the first congruence there are two choices of \(u_i\bmod5\) differing by 1. Since \(48T\equiv3t\bmod5\), the two lifts modulo \(240T\) lie \(96T\) and \(144T\) apart around the circle. Hence the first nonnegative solution is at most \(144T\), and it is positive because \(w\ne0\).

Both normalized residuals \(m_i=(N-B-O(u_i))/(4T)\) are greater than \(T^2>e^{L_0}\) and less than \(83^3T^2\), by the scale interval. For the lower estimate \(172^3-(3060876+\tfrac23 144^3)>4+230\), which absorbs all linear terms even at \(T=1\); the upper estimate uses \(174^3<3060876+4\cdot83^3\). Also \(m_i\equiv i\bmod4\) and \(m_i\equiv\pm2\bmod5\). Thus one of them is represented by the ternary form above. Its coordinates have absolute value strictly less than \(83T\). Use the three pairs \(83T\pm x,91T\pm y,99T\pm z\) and the selected port, via \(O(a+x)+O(a-x)=2O(a)+4ax^2\). This gives exactly seven positive indices.
