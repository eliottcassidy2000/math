# Exact doubling and adjacent phase tests are not jointly stable

December 10, 2026. A companion to [the logarithmic-shift stability theorem](pollock_dyadic_rail_sparse_stable_fourth_phase_tests_20261210.md). Adding the dyadic doubling tests to all adjacent fourth-order tests does **not** recover dimension-free stability, even though it seems to remove the slowly varying additive drift. Binary symbolic dynamics supplies a different escape.

Let \(M=2^n\) and write the odd-rail phase ratio as \(f(k)\) on \(\mathbf Z/M\). Consider both affine fourth-order constraints
\[
 f(k+1)f(0)\overline{f(k)f(1)}=1,\qquad
 f(2k)f(0)\overline{f(k)^2}=1.
\]
They are genuine indexed fourth entries on the odd Fourier rail, since respectively \((k+1)+0=k+1\) and \(2k+0=k+k\) in rail indices. We construct real-signal phase ratios satisfying the exact reality condition \(f(-k-1)=\overline{f(k)}\), with first RMS error \(O(M^{-1/2})\) and second even \(O(M^{-1})\) uniformly, yet staying a fixed RMS distance from every translation.

Use the digital map
\[
 B_n(k)=k\mathbin{\mathrm{xor}}(2k\bmod M)\mathbin{\mathrm{xor}}(4k\bmod M),\qquad
 f_0(k)=\exp(2\pi i B_n(k)/M).
\]
Truncated left shift commutes with XOR, hence \(f_0(2k)=f_0(k)^2\) exactly and \(f_0(0)=1\). If \(k\) has \(t\) terminal ones and is not the wraparound integer, \(k\mapsto k+1\) changes only the \(t+1\) lowest input bits, hence at most the \(t+3\) lowest output bits. The phase difference is \(O(\min(1,2^t/M))\), and the frequency of that \(t\) is \(2^{-t-1}\). The wraparound is one point. Summing the squared bounds gives the adjacent RMS bound \(O(M^{-1/2})\), including the extra anchor \(f_0(1)=1+O(1/M)\).

The XOR map is binary-linear and \(B_n(M-1)=M-3\). Hence \(B_n(M-1-k)=B_n(k)\mathbin{\mathrm{xor}}(M-3)\), which differs from the full complement \(M-1-B_n(k)\) in just the bit of value 2. Thus \(f_0(-k-1)\) is within \(O(M^{-1})\) of \(\overline{f_0(k)}\). On each reflected pair choose the midpoint on the short phase arc between \(f_0(k)\) and \(\overline{f_0(-k-1)}\), and enforce conjugation on its partner. The resulting \(f\) obeys exact reality, is \(O(M^{-1})\) uniformly away from \(f_0\), and retains the two announced test errors.

It remains far from translations. For \(n\ge4\), let \(x_1,x_2,x_3,x_4\) denote the four leading bits of \(k\). The first two output bits are \(y_1=x_1\oplus x_2\oplus x_3\), \(y_2=x_2\oplus x_3\oplus x_4\). Adding \(M/4\) flips \(x_2\) and flips \(x_1\) precisely when \(x_2=1\). So it always flips \(y_2\), flips \(y_1\) precisely when \(x_2=0\), and does not touch any lower output bit. Consequently
\[
 f_0(k+M/4)\overline{f_0(k)}
   =(-1)^{1-x_2} i^{\,1-2y_2}.
\]
The bit \(y_2\) is fair given \(x_2\), so this autocorrelation is exactly zero. The autocorrelation of any character times a scalar phase has modulus one, and changing a unit-modulus signal by RMS \(\eta\) changes its normalized autocorrelation by at most \(2\eta\). Thus \(f\) is at distance at least \(1/2-O(M^{-1})\) from every such phase character. These ratios occur for real signals supported on the odd rail by the exact conjugation relation.

The obstruction is not small spectral noise: it is a nonlinear binary code that transports perfectly under doubling but still varies slowly in the ordinary adjacency metric. This does not say whether other structured \(O(N)\)-query designs, such as ones simultaneously testing independent arithmetic maps, can be uniformly stable.

## A local obstruction: the ratio fails even arbitrarily near a translation

The preceding example stays a constant distance from characters. A rare binary detector makes a stronger point: **even inside an \(o(1)\) RMS neighborhood of a translation** the ratio between phase error and test error is unbounded. Thus a coarse fixed-tolerance test followed only by adjacent and doubling tests cannot give a uniformly stable fine certificate.

For \(x\in\mathbf R/\mathbf Z\), read its binary digits \(\xi_j(x)\) (terminating for dyadic points) and define
\[
 B_d(x)=\sum_{j\ge1}2^{-j}\prod_{\ell=0}^{d-1}\xi_{j+\ell}(x),\qquad
 F_d(x)=B_d(x)-B_d(-x)\pmod1.
\]
The detector output is 1 only on all-one blocks of length \(d\). Binary shift gives \(B_d(2x)=2B_d(x)\pmod1\), whence \(F_d(2x)=2F_d(x)\pmod1\) and \(F_d(-x)=-F_d(x)\). Set \(f(k)=\exp(2\pi iF_d((k+1/2)/M))\). Reflection of a midpoint is exactly \(k\mapsto-k-1\), so the reality constraint needs no repair.

If two binary fractions share their first \(\ell\) bits, their \(B_d\)-values differ by \(O(\min(1,2^{d-\ell}))\). Neighboring midpoints share their first \(n-t-1\) bits when the first address has \(t\) terminal ones, except at the wrap; the same estimates apply to their reflected addresses. Summing by \(t\) gives adjacent RMS \(O((2^d/M)^{1/2})\). The anchor terms \(f(0),f(1)\) are \(1+O(2^d/M)\), since their reflected addresses start with \(n-O(1)\) ones and their own addresses with \(n-O(1)\) zeros.

For doubling, the exact value \(2(k+1/2)/M\bmod1\) and the midpoint of address \(2k\bmod M\) share at least their first \(n-1\) bits (one is the right endpoint of the first half of a dyadic interval of length \(2/M\)). Their reflected addresses likewise share at least \(n-1\) bits, including with the terminating convention. Thus the doubling error is \(O(2^d/M)\), even uniformly.

Meanwhile \(\|f-1\|_2\asymp 2^{-d/2}\) for \(d\) tending to infinity with \(d<n/2\). The upper bound follows from \(\mathbb E(B_d(x)+B_d(-x))\ll 2^{-d}\), because each whole \(d\)-bit block inside the first \(n\) bits has all-one probability \(2^{-d}\), and the remaining weighted tail is smaller. For the lower bound use the event the first \(d\) bits are all ones and the next bit zero, of probability \(2^{-d-1}\). On it \(B_d(x)\in[1/2,3/4]\) and \(B_d(-x)\le 2^{-d}\), so the phase is a fixed distance from 1. Other translations are uniformly separated from the identity, so the nearest one really is the identity once \(d\) grows.

Taking \(d=\lfloor n/4\rfloor\) makes both RMS test errors \(o(\|f-1\|_2)\), even as \(\|f-1\|_2\to0\). The derivative-level issue is not a failure of exact binary shift transport: sparse \(O(1)\) phase excursions matter in RMS and can be hidden in rare digit cylinders.
