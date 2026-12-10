# The exact Artin carry transfer needs only d carry states

December 10, 2026. The [rotated Smith grades](affine_subfield_scalar_marks_full_prime_power_smith_digits_20261210.md) have a finite transfer on the entire degree \(D_i\), of size \(O(dq)\). Split each degree into a genuine small carry and a residue word. The resulting matrix is just \(d\times d\) over a residue group ring, replacing the exponentially large extension-field address by local digit transport. It counts every Smith layer, and can retain the subfield residue rather than dropping it.

Use \(q=p^t\), \(H=q-1\), mark rank \(r\), and unmarked subfield \(\mathbb F_{p^s}\), \(s\mid t\), \(m=p^s-1>1\). Put
\[
c_d(S)=[x^S](1+x+\cdots+x^{p-1})^d,
\]
extended by zero outside \(0\le S\le d(p-1)\). Work over \(\mathbb Z[z,y]/(y^m-1)\) and use carry states \(c=0,\ldots,d-1\). At the \(i\)-th digit use the matrix
\[
(T_i)_{c,c'}=
 z^{\max(0,d-r-c')}
 \sum_{a=0}^{p-1} c_d(pc'-c+a)\,y^{p^i a\bmod m}.
\]
Then the \(z\)-histogram of the noninvariant Smith valuations is obtained from
\[
 \operatorname{Tr}(T_0T_1\cdots T_{t-1})
 =\operatorname{Tr}\big((T_0\cdots T_{s-1})^{t/s}\big)
\]
by **dropping the coefficient of \(y^0\)** and summing the other residue coefficients. The coefficient of \(z^0\) counts unit factors. For any fixed \(p,s\), this uses a number of states independent of \(q=p^t\), and polynomial arithmetic in \(d,t\) (the \(z\)-degree is at most \(t(d-r)\)). This is a transfer for exact integer counts, not a Gaussian approximation. You can also keep the \(y\) register instead of projecting: use the least common multiple of several field orders to compute their intersections and exclusions on the same run.

## The local identity and bijection

Use uncompensated rotated degrees \(D_i\). In the noninvariant sector none of them is a multiple of \(H\), so write \(D_i=Hc_i+R_i\), where \(0\le c_i\le d-1\) and \(1\le R_i\le H-1\). Orient the rotations so that \(pD_{i+1}-D_i=H S_i\), with \(S_i\) one raw digit-column sum. The residue recurrence is
\[
 p R_{i+1}-R_i=H a_i,\quad 0\le a_i\le p-1,\qquad
 S_i+c_i=a_i+p c_{i+1}.
\]
Indeed the first numerator is congruent to zero modulo \(H\), is greater than \(-H\) and less than \(pH\). This is the ordinary digit and carry equation, closed cyclically. Iterating the residue recurrence gives \(R_0=\sum_{i=0}^{t-1}p^i a_i\). The Smith exponent is \(\sum_i\max(0,d-r-c_i)\), because homogenization makes the grade \(c_i+1\).

Conversely, take a closed sequence of carries and output digits of nonzero accumulated residue mod \(m\). Its word gives \(R_0\) and all its cyclic rotations \(R_i\); the all-zero and all-\((p-1)\) words are excluded automatically. Thus \(D_i=Hc_i+R_i\) is valid, and the local step fixes the raw column sum \(S_i=pc_{i+1}-c_i+a_i\). For each such column there are \(c_d(S_i)\) ways to choose the \(d\) digits. Assemble columns independently: the resulting exponent tuple has exactly the prescribed rotated degrees, by uniqueness of the cyclic linear recurrence. This inverse proves the trace formula with the initial digit position distinguished, so there is no unintended quotient by cyclic rotation.

## Checks and the deepest shell

Direct enumeration of exponent tuples matched the small transfer, including:
\[
\begin{array}{c|c|l}
(q,d,r)&m&\text{histogram in increasing valuation}\\\hline
(9,2,1)&2&(16,8,16)\\
(9,2,1)&8&(26,18,26)\\
(9,3,1)&2&(42,56,168,56,42)\\
(4,3,1)&3&(6,6,18,6,6)\\
(64,2,1)&3&(468,342,342,426,342,342,468)\\
(64,2,1)&7&(600,438,495,444,495,438,600)
\end{array}
\]
At the deepest shell all internal carry states are zero (when \(r<d\)), so the transfer reduces to the residue polynomial of carry-free digit choices. For example for \(p=3,d=3,r=1,s=1\) at arbitrary \(t\), that deepest coefficient at valuation \(2t\) is \((10^t-4^t)/2\) for the odd residue. Each digit has multiplicities \(1,3,6\) for output \(0,1,2\), and the two scalar residue characters give \(10\) and \(4\). Thus the ring transfer also isolates the carry-free contribution without ever enumerating extension-field addresses.
