# Three adaptive discrete geometries: common neighbors, divided moments, and Gaussian height

**PROVED:** a stronger planar near-Moore order bound independent of degree-57 existence; an improved modular rank gate on the residual Gewirtz route; the exact synchronized Pollock moment budgets at **every** 3-power; and a two-sided coefficient-height theorem for a second Fermat orientation, with sharp height 1278 at \(F_5\) in the specified chart. These results do not decide abstract Moore existence, global Pollock representations, the planar Jacobian conjecture, or further Fermat primality.

Inherited the [Hadwiger–Nelson spectral transfer](moore57_planar_unit_distance_excess_20261205/README.md), [rooted rank-three transports and adjacent-root defect](moore57_primitive_holonomy_20261207/ADJACENT-ROOTS.md), [three-fiber Smith tests](moore57_switching_flags_20261124/LOCAL-SMITH.md), [Jacobian of marked routes](moore_30240_two_center_function_20261203/JACOBIAN.md), [prime hexagon and shared Pollock moments](prime_hexagon_platonic_fermat_joint_overlap_20261209.md), [coordinatewise Pollock lifts](mixed_harmonic_gauss_fermat_and_pollock_local_20261208.md), [Gaussian Fermat CRT charts](fermat_square_tiling_crt_20261208/README.md), and [fixed-leg Fermat rigidity](fermat_square_torus_first_split_20261209/FIXED-LEG.md).

## 1. Moore/Hadwiger–Nelson: count marked common neighbors, not just a spectral average

Let \(G\) be any \(d\)-regular graph of girth at least five realized with every edge of length one in the plane, and let \(N=|V(G)|\). Injectivity is not required. Sample a uniform translate of a periodic distance-one-avoiding set of density \(\rho\). The captured vertices are independent, and their expected number is \(\rho N\), so there is an independent set \(S\) of size \(s\ge\rho N\). One may take \(\rho=0.22936\) by [Croft's construction, described in Keleti–Matolcsi–de Oliveira Filho–Ruzsa](https://arxiv.org/pdf/1501.00168#page=2). This is the fractional side of the unit-distance coloring idea; the conclusion uses no assumption about its exact chromatic number.

For every outside vertex \(v\) keep the integer \(a_v=|N(v)\cap S|\). Then
\[
 \sum_{v\notin S} a_v=ds,\qquad
 \sum_{v\notin S}\binom{a_v}{2}\le\binom{s}{2}.
\]
The second inequality marks the center of every two-step path between a pair of members of \(S\). The centers cannot repeat for that pair, by girth. In particular, Cauchy applied to \(\sum a_v^2\le s(s-1)+ds\) gives
\[
 N\ge s+\frac{d^2s}{s+d-1}\ \ge\ \rho N+\frac{d^2\rho N}{\rho N+d-1},
 \qquad
 N\ge \frac{d^2}{1-\rho}-\frac{d-1}{\rho}.
\]
This keeps a marked pair count before averaging, in contrast to allowing every vertex an arbitrary spectral slack. It applies regardless of whether an abstract Moore graph exists. For \(d=57\) the continuous lower bound is \(3971.818\ldots\), improving the inherited 3466 planar lower bound.

One more discrete check excludes \(N=3972\), the first possible even order. At this order we can take exactly \(s=912\) vertices in \(S\). There are 3060 outside vertices and \(\sum a_v=51984\). The minimum of \(\sum\binom{a_v}{2}\) occurs at balanced integers (moving one unit from an entry two larger to a smaller entry decreases the sum), here 36 entries of 16 and 3024 entries of 17. Its value is \(415584>\binom{912}{2}=415416\). Thus
\[
 \boxed{\text{Any planar unit-distance 57-regular girth-five-or-higher graph has }N\ge3974.}
\]
Equivalently planar near-Moore excess is at least 724. The step at 3972 is a finite margin of 168, not a heuristic estimate. This does not exclude an abstract 3250-vertex Moore graph, which is not required to be a planar unit-distance graph.

### A construction gate on an actual 56-slot chart

Keep the row permutations of the [rooted construction](moore57_primitive_holonomy_20261207/README.md), not only their first-order rank. Conditionally on degree 57, take a branch triangle whose transport \(P\) is a derangement on the 56 slots with at most eight slots in two-cycles. The prior Gewirtz-adjacent-root theorem supplies such a triangle on either surviving Gewirtz action: it gives a noninvolutory derangement moving at least 48 slots on squaring. This is not assumed in the untested alternating and symmetric holonomy routes.

On the three 55-dimensional sum-zero fibers, use the established Schur elimination for \(A_{\rm leaves}-7I\). At 3 the remaining off-diagonals are \(P+I,P^{-1}+I\), and at 5 the last Schur kernel is that of \((P-I)^2\), in both cases as in the cited three-fiber calculation. At 3 there can be at most \(4+48/4=16\) even cycles: after the two-cycles, an even cycle has length at least four. Thus the full fluctuation rank mod 3 is at least \(55+2(55-16)=133\), up from the generic 109 gate. At 5, two-cycles contribute at most four to the full-slot kernel of \((P-I)^2\). A cycle of length \(l\ge3\) contributes one if \(5\nmid l\) and two otherwise, at most \(2l/5\). So the full-slot kernel has dimension at most 23, and the sum-zero kernel at most 22, since 56 is a unit. The fluctuation rank mod 5 is at least \(165-22=143\), and the full Laplacian rank mod 5 is at least \(58+143=201\). These are additional conditional checks on specific construction routes, not a claim of ruling out a group or a graph.

## 2. Pollock: a planar Jacobian at the first join, a third chart after it

Ask for the **same** \(r\) nonnegative indices to produce prescribed sums of solid numbers. Write \(b_j(n)=\binom n j\), \(j=1,2,3\), and
\[
 (B_1,B_2,B_3)=\sum_i (b_1(n_i),b_2(n_i),b_3(n_i)).
\]
All five solid families are integral linear combinations of these. For example the coefficients of tetrahedra, cubes and icosahedra in this basis are \((1,2,1),(1,6,6),(1,10,15)\); these three rows have unit determinant mod 3. Hence the triple problem is exactly the joint five-output problem for compatible targets over \(\mathbb Z_3\), not five unrelated local representations. The sharp uniform budget is
\[
 \boxed{r_{\min}(3)=4,\qquad r_{\min}(9)=7,\qquad r_{\min}(3^a)=10\ \ (a\ge3).}
\]
This extends the prior six-index theorem at 5. Allowing zero summands or padding a representation with indices \(0\) makes “at most” and “exactly” interchangeable.

Let \(n=x+3t\), \(x=0,1,2\), and \(d(n)=b_1(n)-3b_3(n)\), \(D=B_1-3B_3\). The relevant integral coordinates on each residue chart are
\[
 \left(b_3(x+3t),\ \frac{b_2(x+3t)-b_2(x)}{3},\
                 \frac{d(x+3t)-x}{9}\right).
\]
They are polynomials in \(t\) over \(\mathbb Z_3\). For the last coordinate the expansion is
\[
 \frac12\big(x(2-x)t+3(1-x)t^2-3t^3\big).
\]
Modulo 3 all three coordinates are linear in \(t\), with column
\[
       (1,(2x-1)/2,x(2-x)/2)^\top .
\]
The \(2\times2\) matrix of the first two rows at distinct \(x\)'s is a planar invertibility test. For all three rows, the three distinct \(x\)'s give an invertible Vandermonde change of basis. Ordinary derivatives in the undisassembled monomial coordinates do not see this cleanly at 3; the divisions and the fixed first-digit residue conditions matter.

Write \(c_x\) for the number of indices in category \(x\). The low restrictions are \(D\equiv c_1+2c_2\bmod9\) and \(B_2\equiv c_2\bmod3\). At modulus 3 only the first restriction mod 3 is needed; \(c_1,c_2\) in 0,1,2 can always be chosen and need four in the worst case. Then \(B_3\bmod3\) is freely read from \(\sum t_i\).

At modulus 9 two categories suffice because \((b_3,(b_2-b_2(x))/3)\) lifts nonsingularly in two variables; \(D\bmod9\) is already fixed. For \(b=B_2\bmod3\) and \(h=D\bmod9\), the minimum total counts with at least two occupied categories are shown below. Each entry is obtained just by \(c_2=b\bmod3\), \(c_1=h-2c_2\bmod9\), and allowing \(c_0\ge0\).
\[
\begin{array}{c|rrrrrrrrr}
 b\backslash h&0&1&2&3&4&5&6&7&8\\\hline
0&6&2&3&4&5&6&4&4&5\\
1&5&6&2&2&3&4&5&6&5\\
2&7&6&6&7&3&3&4&5&6
\end{array}
\]
Six cannot attain \((b,h)=(2,0)\) even with one category: \(c_2\in\{2,5\}\) would demand \(c_1\ge5,8\), respectively. Thus seven is exact.

For higher powers, insist that all three categories occur. The analogous counts are
\[
\begin{array}{c|rrrrrrrrr}
 b\backslash h&0&1&2&3&4&5&6&7&8\\\hline
0&7&8&9&10&8&9&10&5&6\\
1&6&7&8&3&4&5&6&7&8\\
2&8&9&7&8&9&4&5&6&7
\end{array}
\]
This follows by taking \(c_0=1\), comparing \(c_2\) to its next two positive candidates in the same class mod 3, and taking least positive \(c_1\); increasing \(c_2\) by 9 just adds nine with the same \(c_1\bmod9\). The nonsingular three-variable Jacobian in the normalized coordinates lifts every compatible target by Hensel, even over all of \(\mathbb Z_3\). Integer representatives of the final inputs give the stated residue result with nonnegative indices; no size bound placing them near an archimedean target follows.

Nine summands already fail at modulus 27. It suffices to prescribe
\[
          (B_3\bmod3,\ B_2\bmod9,\ D\bmod27)=(0,3,3).
\]
The first-digit count possibilities at length nine are only \((6,3,0),(0,6,3),(3,0,6)\) in \(c_0,c_1,c_2\) order. Let \(T_x\) sum the next digits in category \(x\). The linear formulas give \(\sum T_x=0\), \(c_2+3(T_0+2T_1)\equiv3\bmod9\), and \(c_1+2c_2+18T_1\equiv3\bmod27\). In the first case \(T_1=T_0=0\), contradicting the second equation. In the second case the last equation gives \(T_1=1\bmod3\) while the middle gives \(T_1=0\). In the third, the last equation fails outright. Fewer could be padded to nine. This is a repeated-prime obstruction to synchronous slots, despite the good first residue and the much smaller separate Pollock budgets. It is not an obstruction to five tetrahedra when only that one coordinate is prescribed.

## 3. Fermat: a second orientation is a height problem in a named chart

Let \(X\ge2\) be even, \(N=X^2+1\), and suppose \(r^2=-1\bmod N\), \(r\ne\pm X\bmod N\). Put \(d_\pm=\gcd(N,r\mp X)\). Since the factors of \(N\) are odd and the two roots are simple at each of them, the two quantities are coprime, exceed one and multiply to \(N\). This is the prior primitive Pythagorean/Gaussian second-orientation test. Now measure the actual cost of carrying it in a common chart:
\[
 H(r)=\min\left\{\max(|A|,|B|,|C|,|D|):
        r=\frac{AX+B}{CX+D}\pmod N,\quad \gcd(CX+D,N)=1\right\}.
\]
Then
\[
       \boxed{\sqrt{\max(d_+,d_-)/8}\ \le\ H(r)\
                         \le \ (\sqrt{d_+}+\sqrt{d_-})/2.}
\]

For the lower bound set \(P=AX+B,\ Q=CX+D\). Modulo \(N\), \(P-XQ=(A-D)X+(B+C)\) and \(P+XQ=(A+D)X+(B-C)\). They vanish respectively modulo \(d_+,d_-\). Neither coefficient vector is zero, since an identically zero one would make \(r\) canonical with this unit denominator. For \(uX+v=0\bmod d\), the congruence \(X^2=-1\bmod d\) gives \(d\mid u^2+v^2\). Thus each \(d_\pm\le8H(r)^2\).

For the upper bound the lattice \(\{(u,v):uX+v=0\bmod d\}\) is an index-\(d\) Gaussian ideal (check invariance under quarter-turn). A Gaussian generator has squared length \(d\); rotate it so \(u\) is odd and \(v\) even. Take such pairs for \(d_+\) and \(d_-\) as the coefficient vectors of \(P-XQ\) and \(P+XQ\). Sums and differences divided by 2 give integral \(A,B,C,D\) and the stated upper bound. The denominator really is a unit: on a prime of one branch, the other linear form cannot vanish because its squared norm is the coprime other factor, and their difference is \(2XQ\bmod N\).

This also explains why a short relation need not give a unit chart. For \(F_5\), take \(X=65536\) and the noncanonical root \(r\) that is \(X\bmod641\) and \(-X\bmod6700417\). The two factors are prime ([Fermat Search's factor table](https://www.fermatsearch.org/factors/faclist.php)). A small relation with coefficients \((-4,-25,-25,4)\) does hold, but its denominator has gcd 641 with \(N\); it finds a factor instead of giving a unit coordinate. The exact least **unit** height is 1278:
- At height less than 1278 the nonzero coefficient vector for the larger factor has each coordinate below 2556 in absolute value, and norm below \(2\cdot6700417\). Its norm would have to equal \(6700417=409^2+2556^2\). Gaussian unique factorization at this prime allows only the two displayed absolute coordinates up to exchange, impossible.
- At height 1278 take \((A,B,C,D)=(525,-1278,1278,-116)\). The two coefficient vectors are \((641,0)\) and \((409,-2556)\). They have the correct congruences and are primitive at the opposite prime, by their norms. Hence the unit ratio gives exactly the desired root.

Consequently a fixed bounded-height projective chart cannot supply a second primitive orientation on growing Fermat rungs. More generally, finitely many fixed rational functions in \(X\), with unit denominators at the rungs, reduce using \(X^2=-1\) to a fixed finite list of this type; all noncanonical witnesses eventually escape their height bound. This is a sharp reason to let the charts adapt. It does not assert an algorithm for producing the two factors: the upper bound uses both marked Gaussian ideals and their norms. As a Jacobian comparison, Gaussian squaring \((x,y)\mapsto(x^2-y^2,2xy)\) has determinant \(4(x^2+y^2)\), which vanishes precisely along the relevant norm-zero residues at odd divisors of \(N\). The two branches genuinely require separate integral marks; a locally invertible planar continuation does not produce the CRT sign vector.

## 4. Shared construction rule

At Moore keep the **integer neighbor counts with their marked centers**; at Pollock keep the **three divided moment coordinates with their shared indices**; at Fermat keep the **two coprime Gaussian directions and the height of the same rational chart**. In each case a first projection discards exactly a constraint used at the next lift. These are quantitative models of adaptive perspectives, not evidence that the Hadwiger–Nelson or planar Jacobian problems imply the number-theoretic conclusions. A global argument would still have to supply the right chart with bounds while retaining its marks.
