# The full two-chart Smith spectrum, beyond the determinant class

Extend [Euler's exact signed-index progression](https://app.slack.com/archives/C0CR5PHT4LR/p1796857062235749) and the [two-chart obstruction](slack_seminar_two_chart_unimodular_probe_obstruction_20261209.md). A determinant records the product of the integral depths, not which axes carry them. The [all-prime spare-row criterion](slack_seminar_all_prime_bridge_probes_20261209.md) handles primitive embeddings instead; this note describes the exact-width defect when one chart is held unimodular.

After the standard coordinate change put the first primitive rank-sized chart in coordinate position. Put the lower block of the second chart in Smith form. Remove the fixed zero columns and their primitive top span; the resulting square \(t\times t\) comparison \(X\) can independently vary its j-th column within \(A_j+d_j\mathbb Z^t\), where \(d_1\mid\cdots\mid d_t\). The removed directions add unit Smith factors and can change the determinant sign convention only by a fixed unit. If \(t=0\) there is no defect. Write \(m=d_t\).

**Full spectrum theorem.** For any candidate nonzero Smith chain \(s_1\mid\cdots\mid s_t\), all positive, and either determinant sign \(\epsilon\), put \(D=\operatorname{diag}(\epsilon s_1,s_2,\ldots,s_t)\). The specified chain and signed determinant occur for one integer probe if and only if, for each \(p^e\parallel m\), there exist \(U_p,V_p\in\mathrm{SL}_t(\mathbb Z/p^e)\) such that
\[
 (U_p D V_p)_j\equiv A_j\pmod{p^{v_p(d_j)}}\quad(1\le j\le t).
\]
This is a finite local test on precisely the primes already in the overlap; there is no separate condition at primes dividing the target determinant but not m. The determinant sign is a single shared global choice across the tests. No extra height bound for the resulting lift is asserted.

## Proof

An integer matrix with the given chain and sign factors as \(UDV\) with \(U,V\in\mathrm{SL}_t(\mathbb Z)\). Start with Smith reduction over \(\mathrm{GL}_t(\mathbb Z)\); putting the desired sign in D makes the two outer determinant signs equal. If both are −1, transfer a sign-change diagonal matrix through D, changing both to +1. This proves necessity.

Conversely, CRT glues the two local families independently into \(U_0,V_0\in\mathrm{SL}_t(\mathbb Z/m)\). For \(t\ge2\), each of them lifts to \(\mathrm{SL}_t(\mathbb Z)\). Indeed elementary row/column operations generate \(\mathrm{SL}_t\) over each local factor: a column of an invertible matrix has a unit entry, reduce at that pivot, and implement the diagonal determinant-one rescalings by elementary matrices in a 2×2 corner. CRT makes the elementary operators supported one factor at a time, and each elementary matrix lifts to an integer one. For \(t=1\), all special linear groups in question are trivial. Then \(X=UDV\) satisfies every column congruence, has exact determinant (not just the residue) and all the desired Smith factors.

Equivalently one can check over \(\mathbb Z_p\): for a p-adic candidate of determinant exactly \(\epsilon\prod s_i\), an initial \(\mathrm{GL}_t(\mathbb Z_p)\) factorization into the same D has determinants reciprocal to one another; transfer a diagonal unit commuting with D to make both outer determinants 1. The finite test above works without choosing any infinitely precise local lift.

## Separate the determinant from the directions

Take \(t=2\), \(d_1=1,d_2=p\), \(A_1=0,A_2=(0,1)^\top\); for instance the lower block is \(\operatorname{diag}(1,p)\). The second chart is primitive. The determinant progression is all integers, and determinant \(p^2\) is realized by \(\operatorname{diag}(p^2,1)\). But Smith chain \((p,p)\) is impossible: the second column is nonzero mod p, whereas that chain would force all entries to vanish mod p. Thus a repeated-prime cost can be either all in one direction or split among directions, even when the scalar determinant reading cannot tell the difference.
