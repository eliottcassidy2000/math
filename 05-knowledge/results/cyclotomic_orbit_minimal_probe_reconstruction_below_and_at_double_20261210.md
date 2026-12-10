# Minimal-root probes recover the shape at and below double orbit energy

The [exact double shell](cyclotomic_orbit_exact_double_shell_7_15_repeated_axis_20261210.md) and [its independent count](cyclotomic_orbit_gram_double_minimum_shell_357_and_cells_20261210.md) leave three tied geometries at \(2\varphi(d)\). There is a marked scalar that separates them **without unfolding a tensor**, and its top few probe locations recover the ledger itself. Probe a ledger \(v\) against the finite list of minimum vectors \(u\), the signed monomials modulo the kernel. Let
\[
 P(v,u)=\frac{\langle v,u\rangle}{\varphi(d)},\qquad
 R(v)=\max_{\|u\|^2=\varphi(d)}P(v,u).
\]
The pairing is the Ramanujan Gram pairing; the normalization makes minimal vectors have squared norm one.

For a ledger at the exact double shell:
\[
\begin{array}{c|c|c}
 \text{geometry}&R(v)&\#\text{ positive maximizing probes}\\\hline
 \text{two occupied CRT cells}&1&2\\
 \text{seven-axis triple vs majority}&2/3&3\\
 \text{five-axis }2{:}2{:}1\text{ with a three-axis triangle}&3/4&2
\end{array}
\]
Below the double shell, the two roots in every nonminimal ledger are exactly its **two** maximizing probes. This gives a reconstruction rule that is insensitive to shifted-prime collisions of the scalar energy, such as the 19/37 tie.

## Below the boundary

Use the [sub-double slice dictionary](https://app.slack.com/archives/C0CR5PHT4LR/p1796867308974699): a nonminimal ledger below two is \(u+v\) for two distinct signed minimum vectors in one cell, with \(c=\langle u,v\rangle/\varphi(d)>0\). Distinct nonopposite roots have normalized absolute pairing at most \(1/2\): in different cells it is zero, and in a common cell it is a product of local factors \(-1/(p-1)\) over differing odd axes, up to sign. The rank-one 2-axis only contributes the sign. Thus the two roots give \(1+c\), whereas any other nonopposite root gives at most \(1/2+1/2=1\); the two opposites have negative pairing. Hence the maximum determines the unique unordered decomposition, regardless of which local denominators collide.

## The three exact-double cases

If two cells are occupied, a minimum vector can touch only one. Equality at pairing one occurs exactly at the two original vectors, so summing the maximizers reconstructs the ledger.

For the seven-axis split, normalize the common slice to zero and let the three outlier positions carry the same minimal vector \(u\) in the complementary axes. A local root probe in one of the three contributes \(1-2/6=2/3\); outside them its local factor is \(-3/6=-1/2\). The complementary factors are at most one in absolute value. Therefore there are exactly three positive maximizers and their sum reconstructs the ledger.

For the five-axis split, put the singleton slice at zero, the two copies of one value at \(u\), and the two copies of the other at \(v\). In the three-axis lattice \(u,v\) have minimum norm and \(\langle u,v\rangle/b=1/2\). Up to normalizing by the previous minimum \(b\), the possible minimum directions on this triangle are \(\pm u,\pm v,\pm(u-v)\); all later axes are fixed minimal factors. Pairing with a five-axis root means reading a slice and subtracting one fourth of the sum of the other slices. Accordingly the complementary vectors read at the singleton, the \(u\)-pair, and the \(v\)-pair are
\[
 -\tfrac12(u+v),\qquad \tfrac14(3u-2v),\qquad \tfrac14(3v-2u).
\]
Their largest positive pairings with the six triangle roots are \(3/4,5/8,5/8\) respectively, by the normalized inner product \(1/2\). Extra varying axes cannot increase these pairings. The two top probes locate the singleton and recover \(-u,-v\) there. The four probes at \(5/8\) locate the other positions and distinguish the two pair assignments: the \(u\)-positions point in direction \(u-v\), the \(v\)-positions in direction \(v-u\). Hence these two probe levels recover the entire ledger modulo its integral kernel.

The assay therefore reads the hidden arrangement using only reference minima and their Gram pairings. In particular the number of maximizing scalar probes distinguishes the \(7\)-split from the \(15\)-triangle even when both are present in a single conductor, and the values distinguish them from a doubled defect split between CRT cells.
