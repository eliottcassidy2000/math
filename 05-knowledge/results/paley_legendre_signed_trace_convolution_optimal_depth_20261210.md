# Same harmonic energy, different optimal register under signed convolution

December 10, 2026. Following [the scalar trace density](paley_legendre_scalar_trace_exact_extra_bit_20261210.md) and [Euler's conductor energy calculation](https://app.slack.com/archives/C0CR5PHT4LR/p1796903470144239), let \(T=X^2+YZ\) with independent Haar variables on \(\mathbf Z_2\). Use **independent** copies \(T_1,\ldots,T_r\) and put \(S=\sum_i\varepsilon_iT_i\), \(\varepsilon_i=\pm1\). The energy at each conductor depends only on \(r\), but the optimal detection depth depends on the net sign count \(d=\sum_i\varepsilon_i\bmod8\).

For \(r\ge1\), write \(A_j=2^{r(1-3j)/2}\) for \(j\ge2\). Then the exact total variation from Haar is
\[
 \begin{array}{c|c|c}
 \text{net sign count}&\mathrm{TV}&\text{can a fixed depth attain it?}\\ \hline
 d\text{ odd}&A_2/\sqrt2&\text{yes, two bits}\\
 d\equiv0\bmod4&A_2/2&\text{yes, two bits}\\
 d\equiv2\bmod4&A_2/[2(1-2^{-3r/2})]&\text{no}.
 \end{array}
\]
In particular the difference \(T_1-T_2\) has TV \(1/64\), all visible mod 4; the sum \(T_1+T_2\) has TV \(1/56\), and at *every* finite depth some discrepancy remains invisible. Their (squared) energy at every individual conductor is identical.

## Phase of the primitive Fourier coefficient

Use the characteristic function \(\mathbf E e(aT/2^j)\) with \(e(x)=e^{2\pi i x}\), \(a\) odd. Averaging in \(Z\) contributes \(2^{-j}\). The normalized quadratic phase vanishes at \(j=1\); for \(j\ge2\) its magnitude is \(2^{(1-j)/2}\). The unit phases are
\[
 \theta_j(a)=
 \begin{cases}
  e(\chi_4(a)/8), &j\ \text{even},\\
  e(a/8), &j\ \text{odd}.
 \end{cases}
\]
Indeed the unnormalized Gauss sums at \(j=2,3\) are \(2(1+i^a)\) and \(4e(a/8)\). At \(j\ge4\), the odd \(x\) cancel under \(x\mapsto x+2^{j-2}\) and the even \(x\) give twice the sum at \(j-2\). Independence then gives \(\widehat{\mu_S}(a/2^j)=A_j\theta_j(a)^d\); negative summands conjugate the phase. The Fourier series is absolutely convergent (already for \(r=1\)) because \(2^{j-1}A_j\) is summable. The density subtracting 1 has precisely that series, with inverse characters \(e(-an/2^j)\).

## Even net count: radial nesting versus disjoint shells

For all \(j\ge2\), \(\theta_j(a)^2=i^a\) and \(\theta_j(a)^4=-1\). Put \(\sigma=+1\) for \(d=0,2\pmod8\), and \(-1\) for \(d=4,6\pmod8\). Let
\[
 R_j(n)=\sum_{a\bmod2^j\ {\rm odd}} e(-an/2^j).
\]
This is \(+2^{j-1}\) on \(n=0\bmod2^j\), \(-2^{j-1}\) on \(n=2^{j-1}\bmod2^j\), and zero elsewhere.

If \(d\equiv0\pmod4\), the density defect is \(\sigma\sum_{j\ge2}A_jR_j(n)\). It vanishes on odd \(n\); it has sign \(-\sigma\) at valuation one; everywhere divisible by 4 it has sign \(+\sigma\). In the last case the positive \(j=2\) term dominates the whole higher absolute tail, since \(r\ge2\) and the ratio of successive maximum amplitudes \(2^{j-1}A_j\) is \(R=2^{1-3r/2}\le1/4\). Integrating its absolute value by this two-bit sign pattern kills all higher frequencies and gives TV \(A_2/2\).

If \(d\equiv2\pmod4\), the density defect is \(\sigma\sum_{j\ge2}A_jR_j(n-2^{j-2})\). The support at conductor \(2^j\) is exactly the shell \(v_2(n)=j-2\). On it the sign is \(+\sigma\) when the unit \(n/2^{j-2}\) is 1 mod 4, \(-\sigma\) when it is 3 mod 4. The shells are disjoint, hence TV is \(\frac12\sum_{j\ge2}A_j\). At finite depth \(K\ge2\), only \(j\le K\) are seen, and therefore the attainable fraction of TV is exactly \(1-2^{-3r(K-1)/2}\). The needed bit is adaptive: first find the valuation, then ask for the second unit bit. No fixed modulus can attain full TV.

## Odd net count

For \(r\ge3\) odd, the \(j=2\) density defect is \(2A_2\cos(\pi d/4-\pi n/2)\), of constant absolute value \(\sqrt2 A_2\). The higher absolute tail is at most \(2A_2R/(1-R)\) with \(R=2^{1-3r/2}\), strictly less than \(\sqrt2 A_2\). Its sign is therefore that of the first term everywhere and the higher frequencies integrate to zero against that sign. At \(r=1\) this follows directly from the scalar density table (or its reflection). This proves the first line.

At modulus 64 an exact dyadic convolution of the censused input \(X^2+YZ\bmod64\) gives \(1/64\) for the difference and \((1-2^{-15})/56\) for the sum, agreeing with the depth-six formulas. The harmonic amplitudes alone cannot distinguish these signed constructions; the phase reassigns overlapping supports to disjoint shells without changing a single energy.
