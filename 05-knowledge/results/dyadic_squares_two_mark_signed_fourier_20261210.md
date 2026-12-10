# Two phase marks recover the signed density of any dyadic square board

For a sum \(F=\sum_{i=1}^D 2^{d_i}u_i X_i^2\) of independent Haar inputs on \(\mathbb Z_2\), with \(u_i\) odd, the [mixed-clock calculation](https://github.com/eliottcassidy2000/math/commit/8611bf71eae4be73313dfbc4eb4ab0f8bbed8476) shows that all high-band magnitudes forget the unit coefficients completely. Two normalized Fourier phases, one at each conductor parity, recover the *entire signed tail*. Each band in physical space is a translated two-cell difference or a four-cell quadratic sign. No large Fourier table is required.

Let \(m\ge\max(3,2+\max_i d_i)\). Define \(E_m=\#\{i:m-d_i\text{ even}\}\) and
\[
 A_m=\sum_{m-d_i\ {\rm even}}\chi_4(u_i)
       +\sum_{m-d_i\ {\rm odd}}u_i\pmod8,
\qquad
 C_m=2^{(D+\sum_i d_i-Dm)/2}.
\]
Here \(\chi_4\) is 1 on 1 mod 4 and -1 on 3 mod 4; \(\chi_8=(2/\cdot)\) takes values \(+,-,-,+\) at 1,3,5,7 mod 8 and 0 at even arguments. For odd \(a\), the exact Fourier coefficient (positive exponent convention) is
\[
 \widehat\mu(m,a)=C_m\,\chi_8(a)^{E_m}\,\zeta_8^{a A_m}.
\]
Both \(A_m\) and the parity of \(E_m\) depend only on the parity of \(m\); the latter is known from the valuations. The sample at \(a=1\) reads \(A_m\) since \(\chi_8(1)=1\). Thus one sample at each sufficiently high conductor parity, after removing the known amplitude, plus the finitely many low bands, gives the full law.

**Derivation.** The normalized scalar phase at conductor \(j\ge2\) is \(\zeta_8^{\chi_4(a u)}\) for even \(j\), and \(\zeta_8^{au}\) for odd \(j\), from the Gauss base cases at 2 and 3 and divide-by-two recursion thereafter. Multiply over the slots. For odd \(a\), \(\zeta_8^{(\chi_4(a)-a)}=\chi_8(a)\). Replacing \(\chi_4(a)\) by \(a\) in each even-rail phase contributes a factor \(\chi_8(a)\) because its exponent \(\chi_4(u_i)\) is odd.

**Physical space.** Write \(K_m(t)=\sum_{a\bmod 2^m,\ a\ {\rm odd}} \widehat\mu(m,a)e(-at/2^m)\). It vanishes unless \(2^{m-3}\mid t\). For \(y=t/2^{m-3}\) on that divisibility ball, the normalized value \(K_m(t)/(2^{m-1}C_m)\) is
\[
 \begin{cases}
 \mathbf1_{y\equiv A_m\bmod8}-\mathbf1_{y\equiv A_m+4\bmod8},
       &E_m\text{ even},\\[2mm]
 2^{-1/2}\chi_8(A_m-y), &E_m\text{ odd}.
 \end{cases}
\]
Proof: sum first within each of the four odd classes mod 8. This gives zero off the divisibility ball and otherwise one-fourth of the four-term primitive eighth-root sum. The unweighted sum is the displayed two-cell difference; the weighted Gauss sum is \(\sqrt8\,\chi_8\). At any nonzero \(t\), the normalized cylinder masses stabilize exactly once \(m>v_2(t)+3\) and the high-band range is reached. Thus \(1+\sum K_m(t)\), with genuine low bands included, is the locally constant density off zero, using only finitely many terms at each target.

For the binary comparison \(X^2+Y^2\) versus \(X^2-Y^2\), there is no conductor-1 band and the primitive phases for all \(m\ge2\) are \(i^a\) and \(1\), respectively, with common magnitude \(2^{1-m}\). These give
\[
 f_+(2^j u)=1+\chi_4(u),\qquad f_-(2^j u)=
 \begin{cases}1&j=0,\\0&j=1,\\j-1&j\ge2,\end{cases}\quad u\in\mathbb Z_2^\times.
\]
For the sum only conductor \(j+2\) can see \(t\), and for the difference the successive 0-cell wins are followed by one \(-1\) cell. This explains the missing information in equal squared energies in a marked comparison: the two laws move the same signed band either away from zero or onto it. The same formula retains the two marks across all scales for arbitrary coefficients.
