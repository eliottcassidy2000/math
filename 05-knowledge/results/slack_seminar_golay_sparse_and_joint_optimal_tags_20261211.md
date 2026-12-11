# Sharp marked readings for one and two repaired Golay sheets

December 11, 2026. Build on [Euler's one-sheet all-depth scalar decoder](https://app.slack.com/archives/C0CR5PHT4LR/p1796948664698409), [his exact one-sheet alphabet count](https://app.slack.com/archives/C0CR5PHT4LR/p1796948673077909), and [Hadamard's simultaneous carry repair](hadamard_golay_two_sheets_shared_carry_tower_20261211.md). This note measures the number of physical coordinates needed for the one-sheet scalar; the exact alphabet for correcting two errors in the joint sheet; and the difference between linear and nonlinear readouts at radius three.

Write \(V\) for the six-axis signed norm matrix, \(V_i\) for row \(i\), \(g=(1,\ldots,1)\) on the six axes, and \(p_1,p_2\) for the two port coordinates. Let \(c=(0^{10},1,1)\). Let \(L_\pm,L_\Sigma\) denote the two repaired integral lattices and their sum as in Hadamard's note. All errors below are over \(\mathbb Z/3^r\), with arbitrary coefficients on their marked support and the base observation the error modulo the indicated repaired lattice.

## A one-sheet scalar needs precisely five physical coordinates

The reduced saturated space of either sheet is \(W_\pm+\langle c\rangle\). By Euler's short-word classification its only projective lines of weight at most four are \(c\) and the fifteen \(V_i+V_j\) with ports zero. Thus an ambient scalar \(f(z,p_1,p_2)=q\cdot z+bp_1+dp_2\) repairs both-coordinate errors through all depths exactly when
\[
 b+d\ne0,\qquad Vq\in\{g,-g\}\pmod3.
\]
To see the second equivalence, let \(a_i=(Vq)_i\). Their sum is zero. Every pair sum must be nonzero; hence one cannot mix opposite nonzero signs, and at most one entry can vanish. Five equal nonzero entries and one zero have nonzero sum, so all six entries are equal and nonzero. This also shows why the observed restriction is invariant even when the ambient functional is not.

For \(Vq=g\), use representatives \(q_j=0,\pm1\). The integer row sums of \(Vq\) sum to zero. With one, two, or three nonzero entries of \(q\), parity and range force every row sum congruent to 1 to equal respectively \(1,-2,1\), impossible. With four nonzero entries each row sum is either \(4\) or \(-2\), and their zero total forces exactly two rows with sum \(4\). The four signed columns then have plus triples \(B\cup\{i\}\) for the fixed pair \(B\) of those two rows and the four remaining axes \(i\). Conversely all four of these triples are available, one orientation from each distinct unordered three-plus-three split. Thus there are 15 minimal supports with a unique signing for \(Vq=g\), and the same number for \(-g\). Exactly two signed coefficients in each such \(q\) are positive and two negative, since the oriented plus triples are a \(2\!-\!(6,3,2)\) design. In particular \(\sum q_j=0\) integrally.

At least one port is needed. Choosing either port with either sign gives precisely 120 signed five-position scalars (60 projectively). For example, with masks \([7,11,44,28,50,21,26,38,41,49]\), use
\(q=(1,1,-1,-1,0,0,0,0,0,0)\) and add \(p_1\).
Three or fewer duad coefficients cannot repair through depth \(r\ge2\): any missed short line in the saturation lifts to \(3^{r-1}\) times that line inside the repaired lattice and splits into two short errors.

## Two sheets together cost exactly \(2r-1\) ternary digits

Write \(Z=\sum_j z_j\), choose one of the four-term \(q\) above with \(Vq=g\), and define
\[
 f_1=q\cdot z+p_1+p_2,\qquad f_2=Z+p_1 .
\]
Use both to depth \(r\). The lowest digit of \(f_1\) comes free from the base syndrome: \(f_1\bmod3\) annihilates \(W_\Sigma\), since it evaluates to \(1+1+1=0\) on a repaired axis row and to zero on both invariant words (the duad coefficients sum to zero).

These readings separate every two-position error. To see this, the reduction of the saturated joint space has arbitrary port coordinates and duad part \(\operatorname{span}(V_i,\mathbf1)\), i.e. the orthogonal of the core \(U\) in \(k^{10}\). Its nonzero duad words have weight at least four by [the signed incidence check](hadamard_petersen_thirteen_comparison_planes_golay_20261211.md). Thus any nonzero short word in the saturated joint space is either port-only or is a weight-four duad word with ports zero. The pair \((f_1,f_2)\) is invertible on the port plane. A weight-four duad word with \(Z\ne0\) is seen by \(f_2\); one with \(Z=0\) is in the signed row code, hence is one of the \(V_i+V_j\) lines, and is seen by \(f_1\). If two errors give identical readings and syndrome, divide their difference by its lowest nonzero power of 3. Its reduction lies in the saturated space, has weight at most four, and would be killed by both forms, contradiction.

For the matching lower bound, the repaired joint lattice contains \(w_+-w_-\), a primitive port difference, and \(3c\), an independent port direction of order \(3^{r-1}\). Their span is a group of \(3^{2r-1}\) different errors supported on the ports, all with unaugmented syndrome zero. Even arbitrary nonlinear tagging needs at least that many values. Sending \(r-1\) additional digits of \(f_1\) and \(r\) digits of \(f_2\) attains it. This contrasts with one sheet's exact \(r-1\) added digits.

## Radius three: nonlinear tags require only \(r\) digits for \(r\ge6\)

For one repaired sheet, Euler proved that four full-depth **linear** scalars are required at radius three. Nonlinear tags behave differently: the largest fiber at this radius is between \(3^{r-1}+1\) and \(3^{r-1}+210\).

For the upper bound, any prescribed set of at most three marks *not* containing both ports supports at most one error in a syndrome fiber. Otherwise their difference, on dividing by its first nonzero power of 3, belongs to the saturated space and has weight at most three, hence is on the carry line \(c\), impossible on that support. All such supports lie in one of the \(\binom{12}{3}-10=210\) triples not containing both ports. For supports containing both ports there is at most one free duad position. Any two candidates in this class with the same syndrome have exactly the same duad part: their difference has at most two duad positions, and the saturated integral lattice's duad rational span is saturated over \(\mathbb Z_3\) with no mod-3 word supported on one or two duads. Repeated valuation division proves the claim. Their port difference therefore belongs to \(\langle 3c\rangle\) modulo \(3^r\). Indeed the reduction of the sheet itself has no port-only word, and the rational port-only line of its saturated span is precisely \(c\); the repaired lattice intersects that line in \(3\mathbb Z_3 c\). The same holds modulo \(3^r\) by saturation of the duad projection (the signed row space plus the duad constant projects with rank six mod 3). This bounds the whole port class by \(3^{r-1}\).

For the lower bound, add two distinct repaired integral axis rows. The result has four duad coordinates and both ports nonzero, and belongs to the repaired sheet. Split this word as the difference of two errors: one on both ports and one duad, the other on the remaining three duads. Adding any multiple of \(3c\) to the first stays within radius three and preserves the syndrome, and the second is distinct. Thus the largest fiber is strictly bigger than \(3^{r-1}\). For \(r\ge6\), \(3^{r-1}+210\le3^r\), so a nonlinear tag indexing each known syndrome fiber takes exactly \(r\) whole ternary digits. This is an information bound with a finite search decoder, not a fast linear decoder.
