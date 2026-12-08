# A Fibonacci Frey clock on the odd–odd–even Ferrers rows

December 7, 2026. This uses the [Zeckendorf stripe lanes](../ferrers_zeckendorf_stripe_lanes_20261203/README.md), [exact Ferrers update](../colored_ferrers_recursion_20261203/README.md), and [Fano parity of the marked blocks](../chanpak_fano_ferrers_gain_triangle_20261205/README.md). It concerns odd-prime **split multiplicative reduction**, not splitting of the entire curve, and makes no claim at the prime 2.

For \(j\ge4\) put \(A=F_{j-1},B=F_j,C=F_{j+1}=A+B\). These are pairwise coprime. Take the actual Frey-form curve
\[
 E_j:y^2=x(x-A)(x+B).
\]
At an odd prime \(p\) dividing one of \(A,B,C\), the double root is separate from the simple root. Its reduction is nodal; the tangent slopes are the square roots of \(B,-A,A\), respectively. For example \(p\mid C\) makes \(x=A\) the double root and \(x=0\) the simple one, giving \(y^2=A(x-A)^2\) in the quadratic tangent term. Thus split means exactly that the corresponding nonzero coefficient is a square mod \(p\). The model has unit \(c_4\) at these odd primes and is minimal there. These are the usual Frey tangent tests, derived here for an actual Fibonacci identity, not a purported Fermat-last-theorem solution.

### An exact clock for all three split tests

At \(p\mid F_i\), let \(s_i=F_{i-1}\bmod p\). The Fibonacci matrix \(M=\left(\begin{smallmatrix}1&1\\1&0\end{smallmatrix}\right)\) has \(M^i=s_i I\), and its determinant gives \(s_i^2=(-1)^i\). Also \(F_{i+1}\equiv s_i\), \(F_{i-2}\equiv-s_i\). In order \(A,B,C\), the three coefficients tested for squares are therefore
\[
  s_{j-1},\quad -s_j,\quad -s_{j+1},
\]
at the respective marked divisors only. The projective order \(\rho_p\) of \(M\bmod p\) is the rank of apparition of \(p\) in the Fibonacci sequence: \(p\mid F_i\) iff \(\rho_p\mid i\). The scalar is \(s_i=s_{\rho_p}^{\,i/\rho_p}\). This also applies at \(p=5\) without needing a diagonalizable matrix.

Consequences:
* If the packet index \(i\) is odd, only \(p\equiv1\bmod4\) can divide it, and the tangent coefficient has order four. It is a square iff \(p\equiv1\bmod8\), regardless of the sign in the table.
* If \(i\) is even, the sign is \(\pm1\), always a square for \(p\equiv1\bmod4\). At \(p\equiv3\bmod4\) the marked position in the triple and the scalar clock matter. Parity of \(F_i\) by itself gives none of that output.

For \(j=8\), the row lengths \((13,21,34)\) are **odd, odd, even**. At the marked primes \(13\mid A,\ 7\mid B,\ 17\mid C\), the signs are **nonsplit, split, split**: at 13 the coefficient is \(21\equiv8\), a nonsquare; at 7 it is \(-13\equiv1\); at 17 it is \(13\equiv8^2\). This is an infinite physical example, not a claim that every prime in each packet has that label. It repeats whenever \(j\equiv8\bmod1008\). The matrix periods at the three primes are \(28,16,36\), so the common period 1008 preserves the actual residues and the mod-three parity. These periods were checked by matrix powering and testing the prime-factor divisors of each proposed period.

### Same complete block-parity marks, opposite answer at 13

For \(j=14\) and \(j=35\), \(13\mid B\) in both. The block index \(j\) is even in the first case, so the tangent coefficient is \(\pm1\), split at 13. It is odd in the second, so the coefficient is a nonsquare fourth root of unity at 13. Both have \(j\equiv2\bmod3\), hence both have the same odd–odd–even pattern and the same **three ABC Parikh parity vectors** on the three consecutive Fibonacci blocks: for indices at least 3 those vectors repeat with period 3 by the earlier Fano-block calculation. The split difference persists on \(14,35\bmod42\). Hence even all the earlier color-parity side channels cannot decode this local Frey sign. The extra input is the scalar of the Fibonacci matrix, tested in the residue field of a named prime. The color marks and prime labels are genuinely different, not just different drawings of the same three labels.
