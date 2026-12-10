# Read the Chan–Pak count from one phase and one exact residue

December 10, 2026. The [neutral-reference top harmonic](tournament_hamiltonian_paths_stable_zeta_top_harmonic_20261210.md) and [magnetic simplex calibration](magnetic_simplex_zeta_tournament_hamiltonian_path_polynomial_20261210.md) return the Hamiltonian path count via Fourier projection. There is also a **single real phase**, independent of the tournament, from which the count can be read as a prime-power residue, with an explicit precision requirement. This is a count dictionary, not a construction of tournaments of prescribed counts.

For a tournament on \(n\ge2\) vertices put \(d=n-1\). Let \(P_T(e^{i\theta})\) denote the full-support \(-(n+1)\) magnetic zeta after dividing out the known common circuit weight, rotation factor and sign. It is \(\sum_\pi e^{ik(\pi)\theta}\), where \(k\) is the number of forward minus backward steps. Each \(k\equiv d\bmod2\), \(|k|\le d\), and reversing the ordered list makes the coefficients at \(k,-k\) equal.

Let \(Q_T(x)=P_T(e^{i\theta})\) for \(x=2\cos\theta\). This is an integer polynomial with powers only of parity \(d\). Indeed each opposite pair of exponents gives a multiple of the monic polynomial \(C_k(x)=2\cos(k\theta)\), \(k\ge1\), with \(C_0=2,\ C_1=x,\ C_k=xC_{k-1}-C_{k-2}\). The zero-exponent term, when present, contributes its count as a constant. In particular the leading coefficient of \(Q_T\) is \(H(T)\), the ordinary Hamiltonian path count.

Fix an integer \(B\ge2\), evaluate at the one phase \(\theta_B=\arccos(1/(2B))\), and form
\[
M_T=B^d P_T(e^{i\theta_B})= H(T)+B^2b_1+B^4b_2+\cdots \ \in\mathbb Z .
\]
Therefore \(H(T)\equiv M_T\bmod B^2\). If \(B^2>n!\), the least nonnegative residue **is the exact count**. More generally choose \(B=p^r\) to retain \(2r\) base-\(p\) digits together, even when \(B^2\le n!\). The doubled modulus comes from parity of the allowable path defects, rather than numerical cancellation. For example \(B=2\) reads \(H\bmod4\). If the normalized real zeta is only known numerically, error strictly below \(1/(2B^d)\) suffices: multiply by \(B^d\), round to the unique integer, then reduce. The exact count uses one phase at the expense of that precision; no polynomial-time claim is implicit.

The same one phase can recover the entire defect polynomial if desired. Choose \(B^2>2^{d+1}n!\). The coefficient \(\ell^1\) norms of \(C_k\) are at most \(2^k\) for \(k\ge1\) by the recurrence (start at \(C_1=x,C_2=x^2-2\)); the zero harmonic is just constant. Thus every coefficient \(b_j\) lies strictly inside \((-B^2/2,B^2/2)\). Successive balanced residues modulo \(B^2\) recover the monomial coefficients from \(M_T\), and then the monic Chebyshev basis gives the defect histogram by descending triangular subtraction.

## Exact small-order replay

For each labelled tournament of orders 2 through 5, enumerate the ordered lists, tally the signed exponents, and compute \(M_T\) in integer arithmetic. Scaled Chebyshev entries \(u_k=B^kC_k(1/B)\) satisfy \(u_0=2,\ u_1=1,\ u_k=u_{k-1}-B^2u_{k-2}\); for \(k>0\) multiply each \(u_k\) by \(B^{d-k}\) and the number of lists at exponent \(+k\), and add \(B^d\) times the zero-exponent count. Compare \(M_T\bmod B^2\) to the counted lists at exponent \(d\). The exact replay matched all 2, 8, 64 and 1,024 cases, using \(B=2,4,8,16\) respectively. This tests the rational readout, not the continuum heat operator.


## Open endpoint upgrade: one Gaussian prime reads the oriented matrix

The open-port version of the magnetic zeta has a Laurent polynomial \(P_{ij}(z)\in\mathbb Z[z,z^{-1}]\) in each entry. It encodes Hamiltonian lists with ordered endpoints \(i,j\), so it need not be reciprocal. The same one-read principle survives in a split Gaussian prime, without averaging a path with its reverse. Choose \(\pi=2+i\), \(\bar\pi=2-i\), \(p=5\), or any conjugate pair above an odd split prime. At the one unit phase \(z=(\bar\pi/\pi)^r\), take the Gaussian integer
\[
M_{ij}=p^{rd}P_{ij}(z)=
 \sum_{k\equiv d\bmod2} a_{ij,k}
      \pi^{r(d-k)}\bar\pi^{r(d+k)} .
\]
Reduce modulo \(\pi^{2r}\), then multiply by the inverse of \(\bar\pi^{2rd}\) in that quotient. The result is \(a_{ij,d}\), the **oriented** Hamiltonian path count \(i\to j\), modulo \(p^{2r}\). Indeed all \(k<d\) have \(d-k\ge2\), while the conjugate prime is a unit. The natural map from \(\mathbb Z/p^{2r}\) to \(\mathbb Z[i]/(\pi^{2r})\) is an isomorphism: the integer kernel is exactly \((p^{2r})\), and both finite rings have the same cardinality. It follows that \(p^{2r}>n!\) suffices for exact recovery of every entry from one matrix-valued phase; for a numerical output, error \(<1/(2p^{rd})\) in each real and imaginary coordinate suffices before Gaussian rounding. The conjugate residue retains the opposite extreme instead. Thus the two Gaussian prime ideals are literal separate registers for forward and reverse transport.
