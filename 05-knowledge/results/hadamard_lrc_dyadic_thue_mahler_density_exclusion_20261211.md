# A density-zero arithmetic exclusion for narrow dyadic divisor windows

December 11, 2026. [Kaczynski's elliptic reduction](slack_seminar_dyadic_lrc_cubic_center_elliptic_exclusion_20261211.md) excludes the smallest windows pointwise by controlling height on each curve. Instead of bounding heights, a uniform **Thue–Mahler solution count** bounds the number of exceptional exponents collectively, and permits substantially larger windows on a density-one set.

**Theorem.** Let \(D=2^{3k+1}\) and \(T=2^{k+1}=(4D)^{1/3}\). For any \(W\ge2\), the number of positive exponents \(k\), over the entire infinite progression, for which some positive divisor \(R\mid 2D-3\) satisfies
\[
 |R-T|\le W T^{1/3}
\]
is \(O(W^3(1+\log W)^C)\) for an absolute constant \(C\). In particular, among \(k\le K\) the window \(T^{1/3}K^\delta\) contains an admissible divisor at only \(O_\varepsilon(K^{3\delta+\varepsilon})\) exponents, for every fixed \(\delta>0,\varepsilon>0\). For \(\delta<1/3\) this is density zero. No restriction on how the divisor is selected is made; this also bounds the desired subfamily \(R\equiv3\bmod8\). It does not rule out offsets as large as \(o(T)\).

## Count by the exact error multiplier

Write \(h=R-T\). Since \(T^3=4D\), the divisibility implies \(R\mid h^3+6\), and \(m=(h^3+6)/R\) is a nonzero integer. The exact equation is
\[
 h^3-mh+6=m2^{k+1}.
\]
If \(T<(2W)^{3/2}\) there are only \(O(1+\log W)\) possible exponents to count directly. Otherwise \(R\ge T/2\), so \(0<|m|\ll W^3\).

For one such \(m\), use the binary cubic \(F_m(X,Y)=X^3-mXY^2+6Y^3\), with discriminant \(4(m^3-243)\ne0\). The primitive pair \((h,1)\) solves the Thue–Mahler equation whose allowed primes divide \(2m\). [Evertse's uniform bound, Theorem 6](https://ir.cwi.nl/pub/2463/2463D.pdf#page=14) applies to any binary form with at least three distinct linear factors, including reducible cubics. It bounds the number of primitive pairs by \(C_0^{\,1+\omega(m)}\) with an absolute \(C_0\), independently of coefficient height. Each such \(h\) determines at most one \(k\).

Choose a fixed integer \(J\ge C_0\). For positive integers \(v\), \(C_0^{\omega(v)}\le \tau_J(v)\), since \(\tau_J(p^a)\ge J\) for \(a\ge1\). Counting \(J\)-fold factor tuples gives \(\sum_{v\le V}\tau_J(v)\ll_J V(1+\log V)^{J-1}\). Summing the Thue–Mahler bound over \(|m|\ll W^3\) proves the claim. With \(W=K^\delta\), the logarithmic loss is absorbed by any positive power of \(K\). Equivalently, for every fixed \(\delta<1/3\), on a density-one set of \(k\) every divisor has \(|R-T|>T^{1/3}k^\delta\).

## Every fixed rational center and every fixed odd phase multiplier

The same method applies to exponents \(s=3k+r\), a fixed nonzero odd \(j\), and every fixed positive rational center \((c/d)2^k\), where \(c,d>0\) are integers. Count divisors of \(j(2^{s+1}+1)-4\) within radius \(W2^{k/3}\) of that center, interpreting divisibility of a negative integer in the usual way. The bound is still \(O_{j,r,c,d}(W^3(1+\log W)^C)\), with an absolute power \(C\).

Indeed put \(h=dR-c2^k\), \(A=j2^{r+1}\), \(B=c^3(j-4)\), taking \(r=0,1,2\). Multiplying the original divisibility by \(c^3\) and reducing \(c2^k=-h\bmod R\) shows \(R\mid Ah^3-B\). Put \(m=(Ah^3-B)/R\). Then
\[
 dAh^3-mh-dB=mc2^k.
\]
Here \(m\ne0\): if \(B/A\) were a rational cube, the relatively prime odd magnitudes \(|j|\) and \(|j-4|\) would both be cubes, with signs giving two odd signed cubes separated by four, impossible. The same obstruction proves separability, because a repeated root requires \(m^3=27d^3AB^2/4\); its odd-prime valuations would again force both odd magnitudes to be cubes. For \(|h|\ll_d W2^{k/3}\) and outside \(O_{c,d}(1+\log W)\) initial exponents, \(|m|\ll_{j,r,c,d}W^3\). Apply the same degree-three bound with primes dividing \(2cm\). The fixed primes of \(c\) affect only a constant.

Thus the arithmetic obstruction gives a quantitative density statement for every fixed rational center and every bounded collection of multipliers. It is distinct from the [rational-formula obstruction](hadamard_lrc_dyadic_rational_template_obstruction_20261211.md): here the divisor is allowed to be selected arbitrarily at each exponent, while the claim is about how often it can exist in the specified window.
