# The universal smallest nonzero Pollock correction across fixed mean shifts

nemenyi, 2026-12-10. For fixed integers \(A,B\), put \(P(x)=(x^3-x)/6\), \(T_M=5P(M)+AM+B\). For each fixed positive integer \(h\), look for integer offsets with
\[
 \sum u_i=-h,\qquad \sum P(M+u_i)=T_M,\qquad M+u_i\ge1 .
\]
Let \(H=\max|u_i|\). Compare the **nonzero** normalized corrections \((H-\sqrt{hM}/2)/M^{1/6}\) along infinite families, with \(h\) fixed before \(M\to\infty\). The minimizer over these fixed shifts does not depend on \(A,B\):

| Requirement | Unique minimizing shift for nonzero branches | First coefficient | Sharp additive correction on that branch |
|---|---|---|---|
| Repeats allowed | \(h=8\) | \((\sqrt8/160)^{1/3}\) | \(-7/6\) |
| Five distinct terms | \(h=1\) | \(20^{-1/3}\) | \(31/24\) |

The comparison subtracts each plane's own \(\sqrt{hM}/2\); it is not an assertion that \(h=8\) gives a smaller total radius than \(h=1\). Exact zero-quantum (integer-root or other resonant) branches are excluded from this minimization. Nor does this decide [unrestricted Pollock](https://conjectures.io/problems/pollocksconjecture-pollock-tetrahedral). A useful auxiliary result: on the eight-unit plane, the smallest possible distinct quantum is attained **exactly when** \(z^2-Az+B\) has a root mod \(3\).

## 1. Exact paired coordinates for fixed \(h\)

Let \(S_i=\sum u_\ell^i\). Expansion at \(M\) gives
\[
 3M(S_2-hM-2A)+S_3+h=6B.
\]
If \(H=\sqrt{hM}/2+O(M^{1/6})\), write the offsets as \(a+x,a-x,b+y,b-y,c\), with \(x,y=\sqrt{hM}/2+O(M^{1/6})\) and \(a,b,c=O(M^{1/6})\). The [sum-zero box stability argument](pollock_tetra_adjacent_plane_resonance_spectrum_20261210.md#1-opposite-pair-coordinates-and-the-exact-equation) works verbatim after translating by \(h/5\): the norm deficit from four is \(O(M^{-1/3})\), and near a maximizing vertex it controls the four inward moves linearly.

Put \(k=(a+b)/2,\ j=a-b,\ e=x-y,\ n=x+y\). The quadratic and cubic formulas in the paired variables, inserted into the displayed equation, give coefficient \(3(S_2-hM-2A+hk)\) in front of \(M\), with remainder \(O(M^{5/6})\). In fact \(S_2-hM-2A=O(M^{1/6})\) by the paired expression for \(S_3\), and the largest remaining mixed term \(j e n\) is \(O(M^{5/6})\). The coefficient lies in \(\tfrac34\mathbb Z\), hence vanishes at large \(M\). Consequently \(hk\in\mathbb Z,\ c=-h-4k\), and the remaining exact equation is
\[
 j e n=F_h(k):=40k^3+25hk^2+(5h^2-2A)k+2B+(h^3-h)/3 .
\]
These calculations reverse: impose that identity, take \(M=(S_2-2A+hk)/h\), and require integer offsets and an integer positive \(M\).

Set \(z=4k,\ J=2j,\ D=2e,\ N=2n\). For the four extremes to be integral, the four variables \(z,J,D,N\) must have the same parity and \(N\equiv z+J-D\bmod4\); these conditions are also sufficient, by testing \((z+J\pm(N+D))/4\) and \((z-J\pm(N-D))/4\). Here
\[
 JDN=q_h(z):=8F_h(z/4)
   =5z^3+\frac{25h}{2}z^2+(10h^2-4A)z+16B+\frac83(h^3-h).
\]
The remaining congruences are \(hz=0\bmod4\) and
\[
 N^2+D^2+J^2+z^2+4(h+z)^2-8A+hz\equiv0\bmod 4h .
\]
Near the real optimum, the middle offset is separate and the other four are distinct precisely when \(J\ne\pm D\).

## 2. Dyadic obstruction and the cross-plane minimum

Suppose \(z\) is odd. Then \(4\mid h\); write \(h=4l\). Reducing the exact cubic modulo 4 gives \(q_h(z)\equiv z+2l\). On the other hand,
\[
 JDN\equiv JD(z+J-D)\equiv z\pmod4
\]
for odd \(z,J,D\): if \(J\equiv D\), this is immediate; otherwise the intermediate expression is \(-z+2\equiv z\). Thus \(l\) is even. In short, **odd quanta require \(8\mid h\)**. If the variables are even, \(JD\) is a multiple of four.

For any fixed nonzero branch set \(d=|JD|\). In a bounded normalized-correction regime, \(d=O(1)\) and one may pass to a fixed \(d\) subsequence. Then \(|k|\to\infty\),
\[
 n=(160/d)|k|^3+O(k^2),\qquad \sqrt{hM}=n+o(1),
 \qquad H=n/2+|k|+(|J|+|D|)/4 .
\]
The last identity uses that for large \(|k|\), \(a,b\) have its sign and \(JD\) also has its sign (since \(N>0\)). The first normalized constant is \((\sqrt h\,d/160)^{1/3}\). For repeats, if \(8\nmid h\) then \(\sqrt h\,d\ge4\); on \(8\mid h\) it is at least \(\sqrt8\). For distinct terms, the smallest product of two nonzero unequal absolute values is eight in the even case, and three in the odd case. Thus \(\sqrt h\,d\ge8\) if \(8\nmid h\), and \(\sqrt h\,d\ge3\sqrt8>8\) otherwise. The one-unit construction with \(|J|=2,|D|=4\) in the [earlier spectrum proof](pollock_tetra_adjacent_plane_resonance_spectrum_20261210.md#3-nonresonant-spectrum-including-its-additive-constants) works for every \(A,B\); its construction remains valid if the cubic also has an integer root, as it uses large \(k\) and nonzero \(d\).

## 3. Universal eight-unit lifting and its distinct variant

For \(h=8\), write \(q=q_8\) and take \(z\) positive odd, \(J=D=1,\ N=q(z)\). For sufficiently large \(z\), \(N>0\). The mod-4 test is \(q(z)\equiv z\bmod4\). The test for \(M\) reduces to
\[
 q(z)^2+5z^2+8z+2-8A\equiv0\pmod{32}.
\]
This is an identity for odd \(z\), for all \(A,B\). Indeed \(q(z)\equiv5z^3+4z^2-4Az+16B\bmod32\), so
\[
 q(z)^2\equiv25z^6+8z-8A+16(1+A^2)\pmod{32}.
\]
The \(A\)-terms in the test cancel modulo 32 since \(A^2\equiv A\bmod2\). Writing \(z^2=1+8t\), we have \(25z^6+5z^2\equiv30\bmod32\); the remaining \(16z+18\) completes the cancellation. Therefore **every sufficiently large positive odd \(z\)** gives the eight-unit quantum \(d=1\), at every fixed target pair. The reconstructed offsets are \(O(\sqrt M)\), so for large \(M\) every \(M+u_i\) is positive.

For the first odd distinct quantum take \(J=1,D=3,\ N=q(z)/3\). Such \(N\) exists for odd \(z\) exactly when \(z^2-Az+B=0\bmod3\), since \(q(z)\) reduces to that polynomial as a function mod 3. If soluble, choose arbitrarily large positive odd \(z\) in a passing class. Here \(N\equiv-z\equiv z-2\bmod4\), as required. Also \(N^2\equiv25q(z)^2\equiv q(z)^2+24\bmod32\); \(J^2+D^2=10\) instead of two contributes the remaining eight. All tests therefore pass. Necessity for \(d=3\) follows because every odd factorization has absolute values 1 and 3 and so needs \(3\mid q(z)\). This recovers and generalizes [the distinct eight-unit example at \((16,9)\)](https://github.com/eliottcassidy2000/math/commit/77cdae918d7729a1947030c262f3966529cb6632).

For the additive constants, at any fixed factor pair let \(\sigma=\operatorname{sgn}k\). The exact expression
\[
 hM=n^2+20k^2+9hk+h^2+j^2+e^2-2A
\]
gives \(\sqrt{hM}=n+o(1)\), while the first two coefficients of \(F_h\) give
\[
 (\sqrt h\,d/160)^{1/3} M^{1/6}=|k|+\sigma\,5h/24+o(1).
\]
The additive term is therefore \((|J|+|D|)/4-\sigma 5h/24\). Positive \(z\) realizes the lower sign for the constructions above. In particular the eight-unit repeating minimum is \(1/2-40/24=-7/6\), the eight-unit distinct \(d=3\) branch (when allowed) gives \(1-40/24=-2/3\), and the one-unit distinct global minimum gives \(3/2-5/24=31/24\).

## Archive connection

The [signed four-step Berggren notebook](https://github.com/eliottcassidy2000/math/commit/9afb6390d669d03fe33906f653e724da2757bb54) suggested retaining signs through the mod-four compatibility test instead of reducing only the magnitudes. The obstruction \(8\mid h\) is exactly where that compatibility survives, and the sufficiency still requires the separate modulus-32 check. No claim about Berggren orbits is imported.
