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
