# Petersen's five-row limit, the 11-adic fifth row, and a physical Fermat tape

This extends the [7→21→63 path packet](recovered_bridges_hamiltonian_precedence_20261208.md), the [Clebsch/Petersen five-row chart](pollock_five_clebsch_and_defect_20261126/README.md), and the [synchronized shifted-index theorem](carry_prime_axes_simplex_polygonal_local_global_pollock_20261208.md). It proves new structural and constructive results, not the universal Chan–Pak or Pollock claims. Compare the [original Chan–Pak statement](https://www.math.ucla.edu/~pak/papers/DominoPermanent16.pdf#page=17) and [Brady's seven-octahedra paper](https://arxiv.org/abs/1509.04316).

## 1. Exact dimension theorem for affine cubic cancellation

For affine index slots with linear parts \(l_i\), and a common nonzero cubic leading coefficient, cancellation down to degree at most two asks exactly \(\sum_i l_i^3=0\). On the d-dimensional direction space, throw out inactive forms. More generally over any characteristic-zero field, choose v with all active \(l_i(v)\ne0\). Polarizing shows the image direction space is totally isotropic for the nondegenerate diagonal form with entries \(l_i(v)\). Therefore \(d\le\lfloor s/2\rfloor\) for s active rows. Five rows cannot supply a ternary quadratic form by any such affine chart, regardless of its translation centers.

Sharper classification for \(s=2d\) or \(2d+1\), including an optional inactive row. Group proportional nonzero forms, and call a group canceled if its coefficient in the grouped cube sum is zero. There are k canceled groups, using at least 2k rows. Among the remaining m distinct projective forms of rank r all coefficients are nonzero. Flattening the tensor equation \(\sum c_i l_i\otimes l_i^2=0\) into a matrix gives \(\dim\langle l_i^2\rangle\le m-r\). Since r independent forms supply r independent squares, \(m\ge2r\). Equality with m>0 is impossible: in coordinates of a basis selected from the forms, all remaining squares would be diagonal, forcing each remaining form proportional to a basis form. Thus \(m\ge2r+1\). Because \(d\le k+r\), if any uncanceled groups remain and \(s\le2d+1\), all inequalities are equalities at \(s=2d+1\). In particular the directions of canceled groups split off and each is an opposite-slope pair; the remaining directions must have rank r with exactly \(2r+1\) distinct forms.

In that last subsystem the off-diagonal coordinates of all \(l_i^2\) span at most one dimension. A nonbasis form using at least three basis coordinates would determine all other nonbasis forms up to scale: the shared nonzero pair products recover the support and all ratios. But \(r+1\) distinct nonbasis forms are required. Thus each nonbasis form uses exactly two basis coordinates, and the pair is common to all. Any other basis coordinate could not cancel its nonzero cubic term. Consequently \(r=2,m=5\): the only unpaired possibility in a maximal 2d+1 budget has one binary five-form subsystem and d−2 independent opposite pairs.

If all groups cancel, there are d independent directions, with one spare row either inactive or joined to a three-form group. If \(\sum l_i=0\) is also required, a three-form group is impossible: the sum of the three slopes would be zero, and the sum of cubes would equal three times their nonzero product. The binary five-form subsystem, with sum zero, is exactly a line on the Clebsch diagonal cubic. Over Q its fifteen lines are the paired lines listed in the inherited note (see [Huybrechts, Example 2.15](https://www.math.uni-bonn.de/people/huybrech/Notes.pdf)); it has no rational five-active line. Thus **in every dimension**, a maximal rational affine constant-index-sum cancellation chart with 2d rows or 2d+1 rows consists of opposite pairs, with any spare row inactive. Over the reals the extra possibility is exactly a binary golden Clebsch chart plus independent pairs. This classifies the linear mechanism, not nonlinear selectors or genuine unbalanced cubic representations.

At five rows the pairs choose two disjoint edges of \(K_5\); their disjointness graph is literally Petersen. At six active rows, choose a generic direction and split the positive and negative slope signs. An admissible pairing chooses a perfect matching between the two bins, the \(K_{3,3}\) template when d=3. Seven octahedral rows can therefore give three linear quadratic directions plus a singleton, whereas five tetrahedral rows cannot. In the five-active real exception, the two golden Fourier planes each cancel cubically; the mixed triple frequencies \(1+1-2\) and \(2+2+1\) do not. The planes are Galois conjugate, so the real cancellation cannot simply be used as an integer chart.

A deeper geometric version is [Roulleau's Fermat cubic Fano surface](https://arxiv.org/pdf/1001.5111), sections 2–3. Its degree-81 cover of the degree-five del Pezzo branches over ten curves with Petersen incidence. In the four-point blowup model the exceptional curves are the labels \(\{i,5\}\); the transforms of lines through \(\{i,j\}\) are labeled by its complementary pair in \(\{1,2,3,4\}\). Incidence is disjointness. Roulleau's branch lifts \(E_{ij}^{\beta}\) are given by the cone sections \(x_i+\beta x_j=0\); disjoint branch labels meet along the chosen line given by the two pair equations and a zero fifth coordinate. The fifteen paired real charts are the \(\beta=\gamma=1\) lifts at these crossings. This is an incidence mechanism tying the same cubic to Petersen, not a bijection between arbitrary odd polygons and Platonic solids or a degree-57 obstruction.

## 2. The same-index Pollock problem: 11 is the only four-row local obstruction

This section uses **unshifted** indices on both solids:
\[
 T(n)=n(n+1)(n+2)/6,\quad O(n)=n(2n^2+1)/3.
\]
The older centered \((n^3-n)/6\) simultaneous problem instead has a 3-adic fifth-row obstruction. Here five shared nonnegative indices realize *any* prescribed pair of totals modulo any integer. Four rows are locally universal at every prime other than 11. At 11, every pair modulo 11 lifts freely except the pair \((7,1)\); that branch exists at the next precision only as \((480,1376)\bmod121=(117,45)\), and from that precision onward lifts freely.

**Large odd primes with four rows.** Let \(z=4n+1\). The identity \(4T(n)-O(n)=(z^2-1)/8\) and
\(384T(n)=z^3+9z^2+11z-21\) turn the two prescribed totals into prescribed \(Q=\sum z^2\) and \(C=\sum(z^3+11z)\) at primes \(p\ge5\). Use four rows
\(b+a+x,b+a-x,b-a+y,b-a-y\).
Choose b modulo p so \(D=C-3bQ+8b^3-44b\ne0\); at most three choices of b fail. Set \(Q'=Q-4b^2\). The equations become
\[
 x^2=Q'/4-a^2+D/(12a),\qquad y^2=Q'/4-a^2-D/(12a).
\]
Multiplying each RHS by \(a^2\) gives quartics \(a(-a^3+Q'a/4\pm D/12)\). Each is nonsquare (simple root at 0), and their product is nonsquare: after stripping \(a^2\), the disjoint cubic factors both have odd degree. By the classical quadratic character-sum bound, the sum of \((1+\chi(F))(1+\chi(G))\) over a differs from p by at most \(13\sqrt p\) using degrees \(4,4,8\). Delete at most seven union roots, costing at most 28; \(p-13\sqrt p-28>0\) for \(p\ge229\). Thus a,x,y can be chosen nonzero, yielding a nonsingular 2-by-2 Jacobian in x,y and arbitrary p-adic lifting.

**Finite gate, \(5\le p<229\).** Let B be all pair sums of \((T(i),O(i))\) for \(i\bmod p\), and A the subset having two independent derivative columns. Enumerate \(A+B\); the sole missing target is \((7,1)\) at 11. Here is a complete small certificate (all loops run up to 227):
 
    from math import isqrt
    def gate(p):
        pts = [(i*(i+1)*(i+2)//6%p, i*(2*i*i+1)//3%p) for i in range(p)]
        pair = lambda i,j: tuple((a+b)%p for a,b in zip(pts[i],pts[j]))
        r = [(3*i*i+6*i+2,6*i*i+1) for i in range(p)]
        B = {pair(i,j) for i in range(p) for j in range(i,p)}
        A = {pair(i,j) for i in range(p) for j in range(i,p)
             if (r[i][0]*r[j][1]-r[j][0]*r[i][1])%p}
        return {(a,b) for a in range(p) for b in range(p)
                if not any(((a-x)%p,(b-y)%p) in B for x,y in A)}
    for p in range(5,229):
        if any(p%d==0 for d in range(2,isqrt(p)+1)): continue
        assert gate(p) == ({(7,1)} if p==11 else set())

**The exceptional 11 branch.** The only mod-11 quadruple for \((7,1)\) is \((8,8,8,8)\): in B the unique pair value whose complement to (7,1) is also in B is \((9,6)\); it comes only from \((8,8)\) (the tests use the same pair definition above). At 8 both first derivatives vanish mod 11. Hence all four inputs stay at \(4(T(8),O(8))=(480,1376)\bmod121\). Conversely put \(n_i=8+11x_i\) and subtract that fixed pair and divide by 121. Modulo 11 the new output is
\[
 \left(-\sum x_i^2,\ 8\sum x_i+5\sum x_i^2\right).
\]
This is equivalent to prescribing sum and squared sum. On the sum-zero space the ternary quadratic is nondegenerate and isotropic (e.g. \((1,1,2,7)\)); it contains a hyperbolic plane, whose product coordinates can represent every target with one nonzero factor. Center at the prescribed mean, use a nonzero deviation, then the two derivatives are independent. Hensel proves the exact full lift claim. A fifth row chosen from 0 or 1 moves any target off the sole singular mod-11 fiber. Four rows really fail already for \((7,1)\bmod121\).

**Two and three.** Four rows suffice. At 2 use \(n_i=a_i+2x_i\) with residues 0 and 1 both represented and the number of ones matching the octahedral target parity. Read \((\sum T,(\sum O-\sum O(a_i))/2)\). Modulo 2 these are affine in x, with columns \((a_i,1)\); two different residues give arbitrary digits and Hensel lifting. At 3 use \(W=O-T=n^2(n-1)/2\) and \(n_i=a_i+3x_i\). Choose the number of \(a_i=2\) modulo 3 to match \(\sum W\), since \(W(2)=2\) and \(W(0)=W(1)=0\); use at least two different residues. The reduced map \((\sum T,(\sum W-\sum W(a_i))/3)\) is affine with columns \((1,-a_i)\) and likewise lifts. CRT using the input period \(6M\) now gives five distinct positive representatives below or equal to \(30M\) if desired, by putting the representatives in successive intervals of length \(6M\). No size bound commensurate with an arbitrary global height follows.

**Exact real guard.** If \(M=\sum T(n_i),N=\sum O(n_i)\), then \(4M-N=\sum n_i(2n_i+1)\). Let d be the interpolation of \((T(n),n(2n+1))\). Its consecutive slopes \(2(4n+3)/((n+1)(n+2))\) strictly decrease, so d is concave with \(d(0)=0\). For k rows, subadditivity and Jensen give sharp bounds
\[
 d(M)\le 4M-N\le k\,d(M/k).
\]
The sides are attained on the one-index and equal-index rays, respectively. Their main constants are \(2\cdot6^{2/3}\) and \(2k^{1/3}\cdot6^{2/3}\) times \(M^{2/3}\). Thus shared positive rows are confined to a thin strip despite their entire profinite image. In particular literal outputs \((p,7p)\) on the same rows are impossible. Synchronizing distinct target readings remains viable but requires a row change or a different normalization.

## 3. Chan–Pak: physical plus two at Fermat heights, and a sharp port bottleneck

Use ports \(2\to0\to1,\ 2\to1\), and a directed transitive tape \(0,\ldots,m-1\) (these indices name tape sites, not ports). Port 1 beats all tape vertices, which beat port 2. Relative to port 0 label a tape site X when it beats port 0 and Y otherwise. This contains the earlier two-clone ring as the sorted mixed word \(X^aY^b\). The exact path count is
\[
 H=2^m+2+2\left(\sum_{i\in X}2^i+\sum_{j\in Y}2^{m-1-j}\right)
 -[{\rm last}\ X]-[{\rm first}\ Y]+\sum_{i\in X,j\in Y} K(i,j)
\]
with
\[
 K(i,j)=
 \begin{cases}
 2^{m+i-j}+[j=i+1] & i<j,\\
 2^{m+j-i}3^{i-j-1}+2^{i-j-1} & i>j.
 \end{cases}
\]

Derivation by the port order:
- 012: only slots before 0 or between 1 and 2. The former is empty or ends at i in X; the latter must be nonempty. Counts \(1+\sum_i2^i-[{\rm last}\ X]\).
- 120: reflected argument gives \(1+\sum_j2^{m-1-j}-[{\rm first}\ Y]\).
- 201: all sites split freely before 2 / after 1, giving \(2^m\).
- 021: slots before 0, between 0 and 2, after 1. The first is empty or ends at i in X; the second must start at j in Y; the third is free. The first empty gives the j singleton sum. For \(i<j\), i earlier sites and \(m-1-j\) later sites each choose two bins; all intermediate sites choose the free bin. For \(i>j\), there are j earlier and \(m-1-i\) later binary choices, with \(i-j-1\) ternary choices in between. The order 210 gives identical pair counts plus the i singleton sum (slots before 2, between 1 and 0, after 0).
- 102: only the nonempty slots between 1 and 0, between 0 and 2. For \(i<j\) this requires adjacency and gives one choice; for \(i>j\) the middle sites are free in either slot. Add these contributions.

The inversion number I of Y before X is Ferrers area. Sorting a local YX to XY by reversing the tape pair (carry all other comparisons along) decreases H by at least \(2^m\) for \(m\ge3\). For the swapped positions t,t+1 their mutual K contribution does not change. Another site r steps from the nearer of the swapped sites contributes either \(F(r)=2^{m-r-1}+[r=1]\) or \(B(r)=2^{m-r-1}3^{r-1}+2^{r-1}\ge F(r)\) to the decrease. A left X or right Y gives F; the other cases give B. The linear and endpoint terms change by \(2^{t+1}+2^{m-1-t}-[t=0]-[t=m-2]\); summing the F bound gives \(2^m+2-2[t=0]-2[t=m-2]\). Equality holds with all left sites X and all right sites Y. The sorted mixed word has count \(3\cdot2^m+1\) by the displayed formula, and pure words give \(3\cdot2^m-1\). Hence the one-inversion words \(X^aYXY^b\) give \(2^{m+2}+1\) at a boundary and \(2^{m+2}+3\) in the interior. Two inversions already cost at least \(2^{m+1}\) above the sorted band. For m≥4, the physical move \(YXYY\cdots\to XXYY\cdots\to XYXY\cdots\) (one port-contact flip then one tape-pair flip) gives \(2^{m+2}+1\to2^{m+2}+3\). This handles 257→259 and 65537→65539, also the composite F5 rung by exactly the same move. It relies neither on primality nor constructibility.

**Density obstruction for the whole tape.** If 2^m≤X/K, counting all words over all such widths gives O(X/K). At larger widths with outputs ≤X, the sorting inequality forces I≤K (and width O(log X)). For fixed m and X/Y multiplicities, a word of area I is a partition diagram in a fixed rectangle and hence is counted by p(I). There are O(log X) choices of width and O(log X) of letter count, and \(\sum_{i\le K}p(i)\le\exp(O(\sqrt K))\) by the elementary partition generating function. Take \(K=c(\log X)^2\) with c small enough to get \(O(X/(\log X)^2)\) distinct outputs in total. This exact physical lane cannot alone prove Chan–Pak.

## 4. Eisenstein norm from arbitrary modules, not just ordered clones

In the old and new physical skeletons of the preceding note, replace private vertices by arbitrary tournaments \(X,Y,Z\) with uniform outside contacts. Write \(h_X=H(X)\) and \(p_X=P_X(2)=2h_X+Q_X\), where \(Q_X\) is the number of ordered covers by two nonempty directed paths. Skeleton words visit any module at most twice, so its weights are \(h_X,Q_X\) for one and two visits. The old/new run coefficients therefore give
\[
 H_{\rm old}=3p_Xp_Y-h_Xh_Y,\qquad H_{\rm new}=3p_Xp_Yp_Z+h_Xh_Yh_Z.
\]
The card menus likewise become \((p_X,h_X)\), and the projective packet for identical modules on the two sides is exactly the Eisenstein norm \(p_X^2+p_Xh_X+h_X^2\). The marked norm and the ordinary path total are different measurements at the same seam. Arbitrary ordinal transitive padding of the signed old rays only multiplies p parameters by powers of two. It cannot make two of those rays hit \(N\) and \(7N\) on the same \(X,Y\): equality would make \(3p_Xp_Y\) divide a nonzero integer of absolute value at most \(8h_Xh_Y\), but splitting each Hamiltonian path into an ordered two-bin cover gives \(p_X\ge2h_X\), and likewise for Y.

The next proof obligations are now concrete. Pollock needs positive representatives at the right height with an adjustable cubic term; extra finite congruence tests cannot supply it. Chan–Pak needs an attachment richer than the one-contact tape or the fixed two-module sign choice, with room to control the ordinary excess rather than just the marked norm.

## 5. An infinite exact five-tetrahedron / tournament 7× overlap

The impossibility in Section 2 is about *reading the same indices with two different cubics*, not about matching counts using legitimate separate index sheets. With \(U(x)=(x^3-x)/6=T(x-1)\), direct expansion gives
\[
\begin{aligned}
99t^3&=U(t)+U(3t-1)+U(3t)+U(3t+1)+U(8t),\\
693t^3&=U(2t)+U(6t-1)+U(6t+1)+U(7t)+U(15t).
\end{aligned}
\]
In each five-row identity the centered constant and linear contributions cancel exactly; for odd \(t\ge3\) all five indices on each sheet are positive and distinct. Both heights are also ordinary Hamiltonian counts for \(t=3^j,j\ge1\). Use the old H=11 ring, and the H=77 tournament on \(0,\ldots,6\) orienting all comparisons in increasing order except \(05,13,16,35\). Its path-end count vector is \((5,9,7,13,13,5,25)\), obtained by the subset recurrence, summing to 77. Appending \(2+3j\) directed-triangle modules in ordinal sum multiplies each count by \(3^{2+3j}\). The two resulting counts are precisely \(99t^3\) and \(693t^3\). These are composite target heights, not a prime selector, and the two sheets are not a single-arc switch.

An exact obstacle to copying this pure-cube identity with positive affine octahedral indices: for a growing row \(n=at+b\) with \(a>0\), the coefficient of t in \(O(n)\) is \(a(6b^2+1)/3>0\). Any fixed number of nonnegative eventually-positive affine octahedral rows has positive aggregate linear coefficient if there is a growing row. So an octahedral analogue needs to retain a linear term in the target or abandon positive affine rows. The two cubic families genuinely behave differently under this transfer.

## 6. An infinite exact octahedral / tournament 7× overlap

There is a different family that carries the obligatory linear term. Put \(t=6\cdot2^j\) and \(N=(3t+1)(2t^2+1)\), \(j\ge0\). Direct expansion gives
\[
\begin{aligned}
N&=O(t+1)+O(2t),\\
7N&=O(t+2)+O(2t-1)+O(3t)+O(3t+1)+O(1).
\end{aligned}
\]
Both lists consist of distinct positive indices at every such t. The factor 3t+1 is the old \(p_j=1+18\cdot2^j\) rail, while \(2t^2+1=p_{2j+2}\). By the [proved six rails](chanpak_six_rails_zagier_wedge_20261208/README.md), each \(p_i\) and \(7p_i\) has a physical tournament. Ordered joins give the exact new counts \(p_jp_{2j+2}\) and \(p_j(7p_{2j+2})\); one never needs a 7-path factor. For example \(j=0\) gives \(1387=O(7)+O(12)\) and \(9709=O(8)+O(11)+O(18)+O(19)+O(1)\), both ordinary path totals. This has no prime target claim or density guarantee and uses separate actual boards, not one common switch. Together with Section 5 it gives two actual Pollock-to-tournament bridges of different arithmetic types, not merely local congruences.
