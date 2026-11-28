# Petersen between the two planarity obstructions: a 3–4–5 test on integer flows

2026-11-28. This follows the corrected prompt: **Petersen**, not the graph on tournament letters. It joins the [square-sum Kuratowski witnesses and Pell–Pollock cards](../pollock_pell_square_letters_20261128/), the [Pollock handlebody and its parity bit](../pollock_morse_moment_bands_20261128/), the [Clebsch pentagons](../pollock_five_clebsch_and_defect_20261126/), and the [quintic six-sheet marking](../six_sheet_tournament_cubes_20261128/). The graph changes below are exact; the square-sum subdivisions have their own edge lengths. The novelty here is the common integer-flow calculation, not the classical Petersen minors.

In the standard Petersen model, orient the outer edges $u_i\to u_{i+1}$, inner edges $v_i\to v_{i+2}$, and spokes $u_i\to v_i$, with indices mod 5. A circulation is a signed edge assignment of zero net flow at every vertex. Its squared norm is the sum of squared edge currents.

## 1. Two exits from the same Petersen graph

**Contract the spokes.** The quotient is $K_5$ because distances 1 and 2 mod 5 exhaust the unordered pairs of distinct indices. This is a minor, not a subdivision: Petersen is cubic, so cannot house five degree-four branch vertices. Contraction gives a bijection on integral circulations, with each spoke current restored uniquely by Kirchhoff's law.

**Delete one vertex.** Delete $u_0$. Its three former neighbors $u_1,u_4,v_0$ now have degree two. Suppress them to get $K_{3,3}$ with sides $(u_2,v_3,v_4)$ and $(v_1,v_2,u_3)$ in that order. The three length-two paths are exactly the diagonal entries of this matched grid:
$$
 u_2-u_1-v_1,\qquad v_3-v_0-v_2,\qquad v_4-u_4-u_3 .
$$
Every other grid entry is a direct edge. This is a topological minor. The cycle rank stays six in the first operation, and drops to four in the second because deleting one cubic vertex removes three edges. This is a literal comparison to the two Kuratowski outcomes, not a claim that they or Petersen are the same obstruction under subdivision.

The square-sum note exhibited these two obstruction shapes at orders 25 and 34. Its $K_{3,3}$ subdivision is bipartite, whereas $P-u_0$ still contains the inner odd pentagon. The compressed $K_{3,3}$ graph alone forgets the length parities on the branch paths. As a useful bookkeeping rule, suppressing a path of length $\ell$ gives its current squared the weight $\ell$; contraction instead removes edge energy.

## 2. The K5 exit: the Pollock A4 lattice with one congruence

Write outer, inner, and spoke currents as $x_i,y_i,s_i$. The two Kirchhoff equations are
$$
 x_i-x_{i-1}=-s_i,\qquad y_i-y_{i-2}=s_i.
$$
In particular $s\in A_4=\{s\in\mathbb Z^5:\sum s_i=0\}$, the same rank-four lattice used for the Pollock offsets. Put $X=\sum x_i$, $Y=\sum y_i$, $J(s)=\sum_i i\,s_i\bmod5$. Multiply the two equations by $i$ and sum mod 5:
$$
 X\equiv J(s),\qquad Y\equiv 2J(s)\pmod5.
$$
Conversely the recurrences solve integrally for each $s$ and prescribed $X,Y$ satisfying those congruences, since the free integer constant in each pentagon changes its sum by 5. The congruence $Y=2X\bmod5$ is equivalently divisibility of $X+iY$ by the Gaussian prime $2-i$. Write
$$
 X+iY=(2-i)(m+in).
$$
In these coordinates the full lattice constraint is just $2m+n\equiv J(s)\bmod5$.

For fixed $s$, subtract the means of the two pentagon currents. On any nonconstant Fourier mode of order 5 the squared moduli of the two difference operators are $\lambda_1=|1-\zeta|^2,\lambda_2=|1-\zeta^2|^2$, with $\lambda_1+\lambda_2=5$ and $\lambda_1\lambda_2=5$. Hence their inverse energies sum to $\|s\|^2$. Adding the means gives the exact pair of quadratic forms
$$
 \boxed{\|z_{K_5}\|^2=\|s\|^2+m^2+n^2,\qquad
        \|z_P\|^2=2\|s\|^2+m^2+n^2.}
$$
This is an index-five sublattice of $A_4\oplus\mathbb Z^2$ in both cases, with the $A_4$ metric doubled in the Petersen case. Thus the forms have Gram determinants $5\cdot 5^2=125$ and $2^4\cdot125=2000$. They are also the spanning-tree counts: the determinant of an integral cycle-lattice Gram matrix counts trees by Cauchy–Binet on a fundamental cycle basis (a maximal minor is $\pm1$ when its complementary edges form a spanning tree, and zero otherwise). The factor $16$ is exactly the metric change on the four-dimensional spoke part.

**Scaled right-triangle test.** If the two perpendicular lengths are the discarded spokes $a$ and the retained quotient $b$ (allowing a common integer scale), then $a\le b$ is necessary and $b^2-a^2$ must be a sum of two squares. For necessity after scaling by $k$, an inert prime in $b^2-a^2$ still has odd valuation in $k^2(b^2-a^2)$, which is impossible in a Gaussian norm. Conversely, if $b^2-a^2=m^2+n^2$, take the rational spoke vector $(a/2,a/2,-a/2,-a/2,0)$ and scale all coordinates by 10; it is now integral, its $J$ and $2m+n$ (scaled) both vanish mod 5, and the forms give the desired lengths. Thus scale 10 always suffices when the test passes; unscaled admission also tests the congruence and the discrete norm on $A_4$.

For $3,4,5$ the needed extra sum of squares is $16-9=7$, so it fails **at every scale** in the spoke contraction. The next consecutive-leg Pell triple $20,21,29$ passes even unscaled:
$$
 s=(0,-2,2,14,-14),\quad (m,n)=(4,5),\quad
 x=(5,7,5,-9,5),\quad y=(6,-8,8,6,-6).
$$
The three energies are $400$ on the spokes, $441$ on the quotient, and $841$ in Petersen. This is the same next Pell triangle as in the Pollock card, but here the Gaussian norm $41=4^2+5^2$ explains why it succeeds while the earlier one does not. For Pollock the spoke part still supplies $Q=\|s\|^2/2$; the cubic moment is an additional observable, not determined by either flow norm.

## 3. The K3,3 exit does contain an exact 3–4–5

Orient the compressed grid edges from the first side to the second. A circulation is a $3\times3$ integer matrix $Z$ with all row and column sums zero, i.e. the lattice $A_2\otimes A_2$ of rank four. With the marked diagonal of §1,
$$
 \|z_{K_{3,3}}\|^2=\sum_{i,j} Z_{ij}^2,\qquad
 \|z_{P-u_0}\|^2=\sum_{i,j} Z_{ij}^2+\sum_i Z_{ii}^2 .
$$
Each stretched diagonal path supplies one extra copy of the same current. In particular
$$
 Z=
 \begin{pmatrix}
 -2&0&2\\
 1&-1&0\\
 1&1&-2
 \end{pmatrix}
$$
has grid energy $16$ and extra path energy $9$, giving $25$ in the subdivided graph. There are exactly 12 matrices at these marked norms by exhaustive four-coordinate enumeration (the four free entries all lie between $-4$ and $4$), including this one. The failure at the $K_5$ exit and success at the $K_{3,3}$ exit are therefore about **which structure was changed**, not a claim that the digits $3,4,5$ alone predict planarity.

## 4. Six sheets and the older parity bit

Petersen has six perfect matchings. With the standard two pentagons a matching uses an odd number of spokes; it cannot use three because the remaining pair of indices would have to be adjacent in both complementary pentagons. There is one matching using five spokes and one for each possible single spoke (both remaining paths of four vertices have a forced perfect matching). In each case the complement is two pentagons; for a single spoke at 0 the two cycles are $(u_0,u_1,v_1,v_4,u_4)$ and $(u_2,u_3,v_3,v_0,v_2)$.

In the canonical Kneser presentation $KG(5,2)$, a 5-cycle of Petersen literally selects the five edges of a pentagon on the five labels. In fact a label cannot appear in three of those pairs: the three would be independent in the 5-cycle. Counting ten incidences forces degree two at every label, giving a pentagon. Conversely the five edges of any pentagon induce the disjointness 5-cycle. Therefore the six matchings are exactly the six complementary pentagon pairs in the earlier quintic sheet action, equivariantly under permutations of the five labels. Each matching can be the spokes of the same norm calculation.

The lost spoke chain is an even number of edges modulo 2 for every lifted circulation, because all spokes cross between the two pentagons. Hence the $K_5$ parity map from the Pollock handlebody is preserved, with Petersen witnesses. A triangle of the quotient uses both colors (the two complementary pentagons), changes color twice, and lifts to a 5-cycle. Of the fifteen square cycles from the rational lines, ten lift to hexagons and five to octagons: add one spoke at each cyclic color change, and check the three square cycles on any fixed set of four indices. They stay in the index-two even subgroup. This supplies a literal graph lift of the missing odd parity class, independent of the square-sum paths' own signs and lengths.

Run **node replay.js** for the integer flow witnesses and norm tests, the deletion and contraction checks, the six matchings, and the lifted square census. No conclusion about general Pollock, Chan–Pak, or a degree-57 Moore graph follows merely from this correspondence.
