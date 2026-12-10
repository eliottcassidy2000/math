# The dyadic energy jump loses four denominator bits
December 10, 2026. Complement [Euler's odd-prime jump](https://app.slack.com/archives/C0CR5PHT4LR/p1796885974463549) using the [scalar energy formula](collatz_phase_weighted_energy_closed_reciprocal_binomial_20261210.md).

For \(n=2^a\), \(a\ge5\), the exact dyadic valuations are
\[
 v_2(E_{n-1})=2,\qquad v_2(E_n)=4-a,\qquad v_2(\rho_n)=a-4.
\]
Thus the denominator gains \(a-4\) powers of two at the jump, not \(a\). More precisely \(nE_n\equiv -16+2^{a+2}\pmod{2^{a+3}}\). Here \(\rho_n=(3n-5)/E_n\) by the exact pure-screening cutoff. The post-jump statement \(v_2(E_n)=4-a\) also holds for \(n=t2^a\) for any fixed positive odd \(t\) and all sufficiently large \(a\) depending on \(t\).

## The dyadic tail instead of a digit count

The scalar recurrence gives
\[
 S_n=\frac{n+1}{2^{n+1}}\sum_{j=1}^{n+1}\frac{2^j}{j}
      =-2(n+1)\sum_{k\ge0}\frac{2^k}{n+2+k}
      \quad\text{in }\mathbb Q_2.
\]
The infinite series \(\sum_{j\ge1}2^j/j\) is zero: it is \(-\log(-1)\), and the logarithm power series is additive on products in \(1+2\mathbb Z_2\), so \(2\log(-1)=\log(1)=0\). Equivalently substitute \(x=2\) in the convergent power-series identity \(2\log(1-x)=\log(1-(2x-x^2))\).

At \(n=2^a\), \(a\ge3\), the \(k=0\) tail term has valuation \(-1\). Every other tail term is integral. If \(1\le k\) and \(k+2<n\), then \(v_2(n+k+2)=v_2(k+2)\le k\), with the last inequality direct at \(k=1,2\). Otherwise \(k\ge n-2\ge6\) and \(n+k+2\le2k+4<2^{k+1}\), so again \(v_2(n+k+2)\le k\). Accounting for the outside factor of two, \(S_n\) and \(S_n-2\) are odd dyadic integers. For fixed positive odd \(t\) replace the split point \(n\) by \(2^a\). Below it the valuations agree with \(k+2\); above it \(n+k+2\le(t+1)(k+2)<2^{k+1}\) for all sufficiently large \(a\). This proves the stated extension.

In the exact expression
\[
 E_n=(10n^2-20n+26)(S_n-2)-14n+30-\frac{16}{n},
\]
we can read the first term modulo eight. At powers \(n=2^a\), \(a\ge4\), the tail gives \(S_n\equiv1\pmod4\): only indices \(k=0,2\) contribute after the outer factor of two, giving \(-1-2\pmod4\). In checking this, \(k=1,3,4\) are immediate; for \(5\le k<n-2\) use \(v_2(k+2)\le k-1\), and for \(k\ge n-2\) use \(2k+4<2^k\). The first term in the energy is therefore \(2\cdot3=6\pmod8\), while \(-14n+30\equiv6\pmod8\). Hence \(E_n+16/n\equiv4\pmod8\), giving the stated congruence and the valuation for \(a\ge5\). At \(a=4\), the separate value \(E_{16}=113657/819\) is odd, so the valuation formula also holds there. For fixed odd \(t\), integrality of the nonsingular part already suffices for the valuation when \(a\ge5\). Since \(3n-5\) is odd, the screening-rate valuation follows.

For \(b=n-1\), every \(\binom br\) is odd (its binary digits are all ones), so \(S_b-2\) is integral. The coefficient \(10b^2-20b+26\) is divisible by eight because \(b\equiv-1\bmod8\); also \(16/b\) is divisible by eight. The remaining term is \(-14b+30\equiv4\bmod8\), proving the pre-jump valuation. The apparent \(2^a\)-denominator in the binomial sum itself is therefore largely canceled: the surviving energy denominator comes from the scalar correction \(16/n\).
