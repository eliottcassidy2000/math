# Exact extension budgets for descended Petersen shapes and named marks

December 10, 2026. The [twisted projection census](harmonic_dyadic_petersen_frobenius_twisted_unlabelled_projection_counts_20261210.md) counts Frobenius-stable geometric classes, and [Euler's ordered-mark extension](https://app.slack.com/archives/C0CR5PHT4LR/p1796880044548409) includes affine infinity and further named points. Now distinguish the field of the **shape** from the least field on which an actual five-label frame and all named marks can be chosen.

For \(q=2^f\) and \(r\) ordered distinct marks, the counts by minimal extension degree are determined as follows. The only degrees that can occur are \(1,2,3,4,5,6\). At \(q=2\) the distribution is particularly simple:

| Marked class | Minimum degree 4 | Minimum degree 5 | Minimum degree 6 |
|---|---:|---:|---:|
| Lagrangian, no extra mark | 2 | 3 | 1 |
| Full Klein, no extra mark | 3 | 7 | 2 |
| Lagrangian, one affine infinity | 6 | 9 | 2 |
| Full Klein, one affine infinity | 9 | 21 | 4 |

No lower degree appears in these rows. Thus the same \(\mathbb F_2\)-rational geometric class can require a field of order 16, 32, or 64 before a marked projection exists. A field of size 16 being the first that admits *some* chart does not make it sufficient for every descended class.

## Free projective centers: the return permutation is the extension cost

For a conjugacy class \(C\subset S_5\), let \(g\in C\), \(V_g=\#\operatorname{Fix}(g\Phi)\) from the twisted census, and \(d(g)\) the number of fixed duads. Let \(\epsilon_C\) be the contribution of the one nonfree, pentagonal projective orbit to the weighted count \(|C|V_g\). Then the number of free projective geometric orbits in return class \(C\) is exactly
\[
 U_C=\frac{|C|V_g-\epsilon_C}{120}.
\]
The correction is explicit:
* \(f\equiv0\bmod4\): \(\epsilon_1=24,\ \epsilon_5=96\).
* \(f\equiv2\bmod4\): \(\epsilon_{2^2}=120\).
* \(f\) odd: \(\epsilon_4=120\).
All unlisted corrections are zero. This same correction applies to the Klein and Lagrangian censuses, since the sole nonfree orbit is Lagrangian.

For every such free projective class, the minimum extension degree is \(\operatorname{ord}(g)\). There are
\[
 U_C\, (q+1-d(g))_r
\]
Frobenius-stable classes with the \(r\) ordered marks and this return type, all with the *same* minimum degree. Here \((n)_r\) is the falling factorial of a nonnegative integer (zero if \(r>n\)); when \(U_C=0\) the contribution is simply zero. The fixed-duad counts in class order \(1,2,2^2,3,3\cdot2,4,5\) are \(10,4,2,1,1,0,0\); their orders are \(1,2,2,3,6,4,5\).

To prove this, on a free orbit the permutation undoing Frobenius is unique at each representative, and upon relabeling it changes by conjugacy. Thus \(\Phi^k\) fixes a representative precisely when \(g^k=1\). The \(g\Phi\)-descended quotient line has \(q+1\) rational marks, of which \(d(g)\) are forbidden. Choosing ordered distinct permissible marks imposes no additional degree, since \((g\Phi)^{\operatorname{ord}(g)}=\Phi^{\operatorname{ord}(g)}\) on labels and marks. The count \(U_C\) follows by summing over representatives and relabelings as in twisted Burnside: each free orbit of type \(C\) gives exactly 120 pairs.

## The pentagonal orbit: an extra cost of five can come entirely from marking

At a pentagonal center the stabilizer is \(C_5\), and all return permutations lie in one coset of \(C_5\) in its normalizer. The multiplier of that coset on the five cyclic labels is \(q\bmod5\), as follows by squaring the fifth-root projections. If \(f\not\equiv0\bmod4\), every element of the coset has the same order \(e=4/\gcd(f,4)\). The \(r\)-marked classes above it are counted by
\[
 \begin{cases}
 (q+1)_r,& f\text{ odd},\quad e=4,\\
 (q-1)_r,& f\equiv2\bmod4,\quad e=2 .
 \end{cases}
\]
All have minimum degree \(e\): choose a twisted representative and iterate the corresponding return. Here the five-element coset consists respectively of 4-cycles or double transpositions; the counts follow by subtracting their fixed duads and then taking the twisted average. Summing over the 24 centers explains the two correction cases \(120\) above.

If \(f\equiv0\bmod4\), all projective centers of the pentagonal orbit already split. For \(r\) marks the exact distribution is instead
\[
 \begin{array}{c|c}
 \text{minimum degree}&\text{number of classes above the pentagonal orbit}\\ \hline
 1 & \bigl((q-9)_r+4(2)_r\bigr)/5\\
 5 & 4\bigl((q+1)_r-(2)_r\bigr)/5 .
 \end{array}
\]
Indeed ordinary Burnside on the \(q-9\) permissible rational poles counts the first row: a nonidentity rotation fixes only its two eigenpoles, both allowed. Twisted Burnside replaces \((2)_r\) by \((q+1)_r\) in the total count for the four nonidentity twists; none of their duads is fixed. A tuple not represented rationally necessarily has trivial mark stabilizer (a nontrivial stabilizer fixes only eigenpoles). Its correction lies in \(C_5\) and is nonidentity, so the least extension degree is exactly five. For one mark this gives \((q-1)/5\) already split and \(4(q-1)/5\) with the extra degree-five cost. Thus the extension can be caused by a single named pole even when its unmarked projective chart is available over the base.

This is an exact finite-field descent budget for the marked projection model, not an arithmetic lifting claim about an absolute shtuka.
