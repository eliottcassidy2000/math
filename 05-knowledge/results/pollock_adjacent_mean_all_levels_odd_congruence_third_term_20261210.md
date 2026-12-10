# Pollock adjacent mean: parity is free, and the spectrum has a third term

This continues [the extremal paired reduction](https://github.com/eliottcassidy2000/math/commit/e161e78aaa1d72ce7245d9ccf609bc152ab607a2), [Euler's arbitrary-target dichotomy](https://app.slack.com/archives/C0CR5PHT4LR/p1796916746391399), and [his factor-pair correction](https://app.slack.com/archives/C0CR5PHT4LR/p1796916771691789). The factor-pair parity restrictions cost nothing once the odd congruence is soluble, for **every** integral target pair. The same normal form gives the third term and shows what changes when the target cubic has an integer root.

Fix integers \(A,B\), put \(F(x)=(x^3-x)/6\), and consider adjacent-mean rescues of \(5F(M)+AM+B\) using five shifts with sum \(-1\). Let \(E=\max|a_i|-\sqrt M/2\), and set
\[
 P(k)=2B+(2A-5)k+25k^2-40k^3.
\]
For a positive level \(m\), let \(m_{\rm odd}\) be its odd part. The level \(m\) is admissible exactly when \(P\) has a zero modulo \(m_{\rm odd}\). At every admissible level **every positive divisor pair** \(d,e_0\) with \(de_0=m\) occurs along both signs of the large central parameter \(k\). The exact second-level spectrum on this branch is
\[
                  (d+e_0)/2 \ \pm\ 5/24.
\]
In particular its lower endpoint uses the closest divisor pair, with no further parity test. For each chosen pair and sign, write \(c_m=(m/40)^{1/3}\) and \(\epsilon=\operatorname{sgn}k\). Then the third term is
\[
\lim |k|\left(E-c_m M^{1/6}-(d+e_0)/2-\epsilon\,5/24\right)
        =\frac{2A-5}{120}+\frac{25}{576}-\frac m8 .
\]
It reads \(A\), not \(B\); the constant term of the cubic first enters at the next order.

## Uniform parameterization in the bounded-scale regime

The stability argument of the paired reduction applies to the new fixed \(A,B\) without further assumptions. In a sequence with \(E=O(M^{1/6})\), four extremes pair as \(s/2\pm u,t/2\pm v\), the central coordinate is \(w=4k-1\), and comparison of the integral quadratic moment against the leading cube term gives \(Q_2=M+2A+k\) and \(Q_3+3kM=6B-1\). Put
\[
 S=u+v,\qquad e=u-v,\qquad d=s+2k,\qquad
 s=d-2k,\quad t=-d-2k .
\]
Swapping opposite pairs if needed lets us take \(d\ge0\). All of \(k,S,e,d\) are integers, the integrality of the offsets being exactly \(S+e+d\equiv0\bmod2\). Direct substitution gives
\[
       deS=P(k),\qquad
       M=S^2+e^2+d^2+20k^2-9k+1-2A.                 \tag{1}
\]
Conversely these equations and the parity condition, with \(S>|e|\) and large positive \(M\), give a packet by taking the displayed pairs and central coordinate. The required indices are positive along the families below.

On the nondegenerate branch \(m=|de|>0\), the bounded-scale assumption and \(S\sim\sqrt M\) bound \(m\). Pass to a fixed pair \(d,e_0=|e|\) with \(m=de_0\). Necessarily \(S=|P(k)|/m\), \(e=\operatorname{sgn}(P(k))e_0\), and the integrality condition is precisely
\[
P(k)\equiv m(d+e_0)\pmod {2m}.
\]
Modulo the odd part of \(m\) this asks for a zero of \(P\). At 2 the prescribed right side is always even: if \(m\) is even it is immediate, and if \(m\) is odd both factors are odd. Also \(P(k)\) is always even and \(P'(k)\) is always odd. The polynomial \(P(X)\) therefore takes every even prescribed residue modulo any power of 2, by simple-root lifting from modulo 2. CRT proves the complete criterion and both signs of \(k\) are available in each successful progression. No statement that singular roots lift at arbitrary odd primes is needed: the test is directly modulo the whole odd part.

For large \(|k|\) the exact maximum among the four extremes is \(S/2+|k|+(d+e_0)/2\), as \(P(k)\) has sign opposite to \(k\). Equation (1) gives
\[
\frac{S-\sqrt M}{2}=-\frac{m}{8|k|}+O(|k|^{-2}),\qquad
c_m M^{1/6}
   =|k|-\epsilon\frac5{24}
    +\left(\frac{5-2A}{120}-\frac{25}{576}\right)\frac1{|k|}
    +O(|k|^{-2}).
\]
The second expansion is just the cube root of \(|P(k)|/40\): the correction from \(M-S^2=O(k^2)\) contributes only \(O(|k|^{-3})\) there. This proves the stated constants. In particular for \((A,B)=(16,9),m=1\) the \(1/|k|\) coefficient after the best second term is \(413/2880\).

## The degenerate branch has a different kind of spectrum

If \(de=0\), (1) requires an integer root \(k_0\) of \(P\). If such a root exists, the finite accumulation values of the **unnormalized** overhead among packets with bounded overhead are exactly
\[
         \min_{P(k_0)=0,\ k_0\in\mathbb Z}|k_0|
                  +\tfrac12\,\mathbb Z_{\ge0}.
\]
Indeed bounded overhead forces \(k,d,e\) bounded and then \(de=0\) for large \(S\) by (1). With either \(d=0\) or \(e=0\), the largest extreme over \(S/2\) is exactly \(|k_0|+\max(d,|e|)/2\), and \(R-\sqrt M/2\) differs from that by \(o(1)\). Conversely choose \(d\ge0,e=0\), and let \(S\) grow with the correct parity. This attains every indicated half-step using a root of smallest magnitude.

On this degenerate branch the finite *normalized* limits of \(E/M^{1/6}\) fill \([0,\infty)\), rather than forming a discrete spectrum: keep \(k=k_0\), \(e=0\), and take \(d\sim2c S^{1/3}\) with the parity of \(S\), for any \(c\ge0\). Equation (1) gives \(M\sim S^2\), and the normalized overhead tends to \(c\). This does not alter the discrete positive-level statement for \(de\ne0\), and explains why assuming no integer root is essential to an exclusively discrete description.

All statements concern the specified adjacent mean and fixed diagonal target family, not unrestricted Pollock.
