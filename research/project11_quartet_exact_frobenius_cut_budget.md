# Exactly two Frobenius cuts repair the original Witt quartet

[The first-digit quartet](https://github.com/eliottcassidy2000/math/blob/b1d484dbd3d1d29e5e10edbb59227c2eb3e76ff9/research/project11_uniform_four_phase_witt_obstruction.md) admits two distinct repairs. Extending the unramified degree by \(p\) and allowing a longer period repairs the four named phases with a single lifted seed. Staying over the original ring requires severing **exactly two** equivariance relations. It is not an obstruction to independent lifts of the points.

## Model and criterion

Take the marked period \(N=p(p-1)\), and its full directed cycle of residue points \(P_0,\ldots,P_{N-1}\). Four points are marked as in the first-digit packet. At every retained edge impose \(\widetilde P_{i+1}=\sigma(\widetilde P_i)\), including the wrap edge if retained. Impose collinearity only on the four marked lifts, modulo \(p^2\). A cut is deletion of one directed cycle link, not deletion of a marked point. Over the original unramified ring:
 
- Zero or one cut cannot work. The remaining graph is connected, and \(\sigma^N=1\) on the ring. Even the removed edge around a single path holds automatically.
- Two cuts work **iff they fall in different gaps between successive marked vertices**. If they fall in the same gap, all four are in one uncut arc, so the earlier obstruction still applies. Otherwise there are separate seeds for the two arcs. With a \(3+1\) split, lift the triple on one line by the first-digit result, and choose the singleton on that very line. With a \(2+2\) split, choose any lift of the residue line and fit each pair to it as below.

If the four cyclic gaps have lengths \(g_1,\dots,g_4\) counting cycle edges, exactly \(\sum_{i<j}g_i g_j\) unordered two-cut sets work. The forbidden sets number \(\sum_i\binom{g_i}{2}\). This is a marked-cycle count, not a count of different lines or lifts.

## One prescribed line is always available for a linked pair

This part works at any precision. Let the chosen lifted line be \(A=LB+C\) in the two affine coordinates. In one arc suppose the two marked residues are separated by \(r\) Frobenius steps. At the first mark put \(A=LB+C\) and require
\[
 \sigma^r(A)=L\sigma^r(B)+C
 \quad\Longleftrightarrow\quad
 (\sigma^r L-L)\sigma^r B=C-\sigma^r C .
\]
The coefficient is a unit: the line's residue slope is on the degree-\((p-1)\) eigenline, and the two marked multiplier addresses differ. Hence this determines \(B\), then \(A\), uniquely. Their residues are the desired marks because the same invertible equation holds for the prescribed residue pair. Propagate in both directions along the remaining links of the arc. A singleton needs only one arbitrary lift on the chosen line. In a \(3+1\) split this argument uses the line supplied by the original triple lift, not a claim that the triple lies on every line.

Consequently the two-cut minimum holds even for **exact** lifts over the original ring: choose a (2+2) split and any exact lift of the residue line. The number of such balanced cut sets is (g_1g_3+g_2g_4); the argument does not promise every (3+1) split at all depths. In the degree-60 example, the cyclic labels (0,18,21,27) have gaps (18,3,6,33): exactly 1,071 two-cut sets work mod 25, of which 207 are balanced and therefore work at all depths. The recent [growing-field tower](https://github.com/eliottcassidy2000/math/blob/30459a23eace691ed61cea8c313d98fb0523d193/research/project11-named-quartet-coherent-unramified-tower.md) instead pays for that precision by allowing the coefficients to leave the original field; it can retain one seed along the whole path, which the two-cut repair need not do.

## Why this is different from scalar extension of a linear contradiction

Over a degree-\(p\) extension of the original coefficient ring, keep the same \(N\)-site residue cycle but do not assume that \(\sigma^N\) fixes the new corrections. All edges kept still force descent and fail. A single cut works: use the repaired quartet from the [extension theorem](https://github.com/eliottcassidy2000/math/blob/b1d484dbd3d1d29e5e10edbb59227c2eb3e76ff9/research/project11_uniform_four_phase_witt_obstruction.md), taking each phase increment as its representative along the remaining directed path. The proof only needs the residues of those phase increments modulo \(p\) and their old multiplier addresses; the longer-block argument is unchanged for any path start. Thus the minimum changes from two cuts to one, never zero. Completely forgetting equivariance permits the quartet on any line lifting its residue line, by choosing each point separately.

The [same-core pencil fixture](https://github.com/eliottcassidy2000/absolute-shtuka/blob/3a55792883c053865ce0a403427c5790cfaa44dd/notes/project11-same-core-graphs-exact-witt-incidence-q3-q5.md) supplies the contrast: its quinary inconsistent row combination is plain scalar-linear, so even arbitrary individual graph corrections after field extension cannot solve it. The [Hesse rigidity bank](https://github.com/eliottcassidy2000/math/blob/4fa57b776d5b3b66393802418319f76b17310e02/research/project11_q4_hesse_chart_seven_secant_rigidity.md) likewise retains its defect after scalar extension, while the [marked Mills clock](https://github.com/eliottcassidy2000/math/commit/11d5b443a42df3660a33032894198a2ec60d9368) suggests keeping the named sites while changing their period. These are three separate tests. Neither longer clock nor cutting constraints constitutes a source-derived global lift.
