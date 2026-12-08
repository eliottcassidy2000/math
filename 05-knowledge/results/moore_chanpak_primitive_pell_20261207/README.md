# Primitive triples that carry both the Chan–Pak and Moore coordinates

**Status.** Exact arithmetic classifications, explicit infinite tournament families, and a symmetry obstruction. Neither Chan–Pak nor the degree-57 Moore graph problem is solved. This connects the [rooted Moore chart](../moore57_primitive_holonomy_20261207/README.md), [previous 7/21 clock](../chanpak_7_21_clock_carry_20261207/README.md), and the same four-core [tournament construction](../chanpak_7_21_clock_carry_20261207/DEPTH-ELEVEN.md).

## 1. Do not put 7 and 21 on the wrong leg

Set \(D(q)=q^2+q+1=N_{\mathbf Z[\omega]}(q-\omega)\), where \(\omega^2+\omega+1=0\). The primitive triangle with \(c-b=1\) at parameter \(q\ge1\) is
\[
(2q+1,\;2q(q+1),\;2q(q+1)+1)
=(\sqrt{4D-3},\,2D-2,\,2D-1).
\]
Thus it is the *height* \(D\), not the odd leg, that can be read as a Chan–Pak path count or as a Moore degree. This is also the point count in a projective plane of order \(q\) when that plane exists. The relevant first marks are

| \(q\) | \(D(q)\) | primitive triple | reading |
|---:|---:|---|---|
| 1 | 3 | \((3,4,5)\) | Petersen degree |
| 2 | 7 | \((5,12,13)\) | Hoffman–Singleton degree; forbidden tournament height |
| 4 | 21 | \((9,40,41)\) | forbidden tournament height; Moore spectral failure |
| 7 | 57 | \((15,112,113)\) | remaining Moore degree; realized tournament height |
| 11 | 133 | \((23,264,265)\) | \(7\cdot19\), realized tournament height |

This is a different chart from placing \(H\) on the odd leg. On that chart, \(H=xy\) with \(x<y\) odd and coprime gives \((H,(y^2-x^2)/2,(y^2+x^2)/2)\). For example 7 gives \((7,24,25)\); 21 gives \((21,220,221)\) and \((21,20,29)\). For 57 the corresponding two are \((57,1624,1625)\) and \((57,176,185)\). The secondary charts for 21 and 57 both have gap \(c-b=9\): the \(3\)-factor is shared, while the other factor is 7 or 19. An ordered join multiplies tournament path counts, but is not a rule to recognize Moore eigenvalue integrality or primitivity.

For the Moore condition along the first chart, the nontrivial eigenvalues of \(A^2+A-(d-1)I=J\) are \((-1\pm s)/2\) with \(s=2q+1\) for \(d=D(q)\). Trace zero makes \(s\mid d(d-2)\); \(16d(d-2)=(s^2+3)(s^2-5)\), so \(s\mid15\). For \(q\ge1\) this leaves \(q=1,2,7\). In particular \(s=9\) at \(D=21\) is rejected, while \(D=57\) survives this test but is not constructed.

## 2. Two Pell rails, and the exact 19 fork

For \(D(Q)=mD(q)\), set \(X=2Q+1,\ Y=2q+1\). Then
\[
X^2-mY^2=3(m-1).
\]
This is the exact dilation law on the primitive-triangle height chart.

* **Tripling.** \(X^2-3Y^2=6\). All nonnegative-\(q\) solutions come from \(3+\sqrt3\) by successive multiplication by \(2+\sqrt3\). Indeed for odd \(Y\ge3\), the inverse sends \((X,Y)\) to \((2X-3Y,2Y-X)\), with both positive and the second smaller; \(Y=1\) gives \(X=3\). Height pairs begin \(1/3,\ \mathbf{7/21},\ 91/273,\ 1261/3783,\ 17557/52671\).
* **Sevenfold.** \(X^2-7Y^2=18\). The complete positive odd seed list is \((5,1),(9,3),(19,7)\); iterate \(8+3\sqrt7\). Its inverse sends \((X,Y)\) to \((8X-21Y,8Y-3X)\), both positive for odd \(Y\ge13\), with \(Y\) decreasing. Testing odd \(Y<13\) gives exactly those seeds. Height pairs start \(1/7,\ 3/21,\ 13/91\) on the three rails. In particular **13 → 91 → 273** is a literal sevenfold-then-triple chain in both primitive heights and realized tournaments.

A sharper question: **when are both \(3p\) and \(7p\) primitive-triangle heights?** Here \(p\) is an integer, not assumed prime. For \(D(q)=3p,D(r)=7p\), put \(Y=2q+1,\ X=3(2r+1)\). Then
\[
X^2-21Y^2=36,\qquad p=(Y^2+3)/12.
\]
All positive odd solutions are precisely the steps \(j\equiv1,2\pmod3\) in
\[
X+Y\sqrt{21}=6\left(\frac{5+\sqrt{21}}2\right)^j .
\]
To see completeness, any solution has \(X,Y\) of the same parity and \(3\mid X,Y\). For \(Y>3\), inverse multiplication by the half-unit sends \(Y\) to \((5Y-X)/2\), strictly between 0 and \(Y\), and \(X\) remains positive. The only nonnegative solutions with \(Y\le3\) are \((6,0),(15,3)\), which are already on the orbit. The cube of the half-unit is \(55+12\sqrt{21}\), preserving parity; the first three phases have \(Y=0,3,15\). The first two odd phases give \(p=1,19\), then \(9919,227701,119997901,2754724519\), alternating on the two rails. Each rail alone follows \(p_{n+2}=12098p_{n+1}-p_n-2160\): on the three-step orbit the invariant \(Y_{n+1}^2+Y_n^2-110Y_nY_{n+1}=5184\) gives the recurrence after squaring and substituting \(12p=Y^2+3\).

So **19 is the first nontrivial double-axis fork**, and the only nontrivial one whose triple side can be a Moore degree: \(19\mapsto57\) and \(19\mapsto133\). Its two odd legs are 15 and 23. The \(p=1\) fork instead gives degrees 3 and 7. These are exact statements about the arithmetic intersection, not about all Chan–Pak counterexamples.

The norm also makes the 7/21 clock literal: \(4-\omega=(1-\omega)(2-\omega^2)\), and \(N(1-\omega)=3\). At 57, \(7-\omega=(1-\omega)(5+2\omega)\), with norm of the second factor 19. On the entire \(7p\) rail, \(7\mid D(q)\) iff \(q\equiv2,4\bmod7\), and writing \(q=7u+2,7u+4\) gives respectively
\[
D(q)/7=7u^2+5u+1,\qquad 7u^2+9u+3.
\]
For example these come from dividing \(q-\omega\) by \(2-\omega\) or its conjugate \(3+\omega\). If \(p\ne3\) is prime on this chart, then the order of \(q\bmod p\) is 3, so \(p\equiv1\pmod3\). Moreover only \(O(\sqrt X)\) prime candidates up to \(X\) can occur here even without this congruence. The primitive-height rail therefore cannot by itself replace the arbitrary-prime Chan–Pak target.

## 3. Tournament equalities, not just a numeral analogy

An ordered join multiplies path counts, so adjoining a directed 3-cycle realizes the triple of any realized height. For a fixed \((q,Q)\) on the tripling rail this exactly respects the primitive height map, with no claim that a single arc flip makes the join. The sevenfold rail does not have an analogous uniform join: 7 itself cannot be the path count of a joined factor.

Use notation J/m/(x,y) of the [retained core bank](../chanpak_7_21_clock_carry_20261207/DEPTH-ELEVEN.md), with J one of P,C,L,U. The seven steps \(q=9\) through \(25704\) immediately after the forbidden 7 on the tripling rail are covered as follows (\(D(0)=1\) is transitive):

| \(q\) | \(D(q)\) | witness |
|---:|---:|---|
| 9 | 91 | C/19/(1,0) |
| 35 | 1261 | L/14/(8,0) |
| 132 | 17557 | U/10/(9,5) |
| 494 | 244531 | L/63/(7,123) |
| 1845 | 3405871 | U/85/(10,953) |
| 6887 | 47437657 | L/39/(9,19667) |
| 25704 | 660721321 | L/94/(4,550198) |

The first five nonnegative levels of the double-axis orbit that have \(p>1\) and integer \(p\) also have represented \(p\) and \(7p\); \(3p\) follows by join.

| \(p\) | witness for \(p\) | witness for \(7p\) |
|---:|---|---|
| 19 | C/19/(0,0) | P/39/(4,0) |
| 9919 | U/117/(6,4) | U/52/(6,31) |
| 227701 | P/102/(13,85) | L/17/(6,1006) |
| 119997901 | L/65/(13,35395) | U/40/(14,174705) |
| 2754724519 | U/75/(12,656427) | C/100/(12,4526000) |

An **infinite** exact tournament family hits the sevenfold norm coordinate, not only Pell samples. In L with apex mask 90, put \(B=2^k,\ k\ge1\), and use flank addresses \(x=9B-1,\ y=B-1\). Here the exact profile is
\[
H=5(f(x)+f(y))+256xy+166x+154y+2(x\bmod2)+113.
\]
Both addresses are odd, \(f(B-1)=0\), \(f(9B-1)=f(8)=8\) by deleting the all-ones suffix. Therefore
\[
H=2304B^2-912B+91=D(48B-10).
\]
This is divisible by 7 exactly at \(k\equiv1\bmod3\), and is never divisible by 3. At \(k=1,4\) the corresponding prime cofactors are 1069 and 82189, both independently represented, by P/12/(1,4) and L/54/(9,33). Literal subset DP on the actual high-side tournament checks the first four \(k\), with heights 7483, 33307, 140251, 575323. This proves an infinite family of realized heights with 7 dividing the height; it does not prove infinitely many of the cofactors prime or realize all of the cofactors.

## 4. A Singer clock that cannot be made into a symmetry of either target

For prime-power \(q\), the [Singer action](https://www.combinatorics.org/ojs/index.php/eljc/article/download/v20i1p38/pdf/#page=9) on the points of \(\mathrm{PG}(2,q)\) is \(\mathbb F_{q^3}^\times/\mathbb F_q^\times\cong C_{D(q)}\). Frobenius conjugates its translations by the multiplier \(q\). The 7-subgroup has multipliers 2 on the \(q=2\) plane and 4 on the \(q=4\) plane, opposite generators of the third-root clock modulo 7. In the \(q=4\) plane the subfield \( \mathbb F_8\subset\mathbb F_{64}\) gives a seven-point Fano subplane, and the three cosets of its \(C_7\) orbit partition the 21 points. This explains the \(7\to21\) geometry separately from counting tournament paths. At \(q=7\), the Singer group instead has order \(57=3\cdot19\); multiplier 7 has order three on \(C_{19}\).

* **Tournament side.** If an \(N\)-vertex tournament respects a regular \(C_N\) Singer action, put the vertices in its cyclic coordinates. Exactly half the \(\varphi(N)\) unit differences are oriented forward. Each such difference gives \(N\) distinct Hamiltonian paths by walking the cycle in that step from each start. For \(N=7,21,57\) this already gives more than \(N\) paths (and the quotient by \(N\) is odd by Rédei). The norm is a size of a symmetry group, not the path count of the fully symmetric tournament.
* **Moore side.** A cyclic Singer action transitive on the 57 branches at a fixed root could not be an automorphism action of a Moore graph. Its order-three element would fix the root alone: it fixes no branch, hence no leaf. For any order-three automorphism in a triangle-free graph the adjacency displacement \(a_1=\#\{v:v\sim gv\}\) is zero, since a displaced adjacent pair would form a 3-cycle. In a degree-57 Moore graph the spectral projector gives \(\operatorname{tr}(gE_7)=(a_1+8a_0-65)/15\), where \(a_0\) counts fixed vertices. At \(a_0=1\) this is \(-57/15\), impossible because it is a rational algebraic integer. This is a direct proof of the needed order-three obstruction, not an assumption of vertex transitivity. It matches the case in [Mačaj–Širáň's automorphism study](https://doi.org/10.1016/j.laa.2009.07.018).

The *smaller* Frobenius fragment \(C_{19}\rtimes C_3\) in the projective normalizer has a different implication, conditional on preserving that projective action at a Moore root. Its order-three element fixes three branches. In each fixed branch it fixes a number of leaves congruent to \(56\bmod3\), in particular at least two. The fixed graph inherits unique common neighbors for nonadjacent fixed vertices, and degrees of nonadjacent vertices in that fixed graph coincide by commuting its adjacency matrix with \(A^2+A=J+\operatorname{diag}(\deg)-I\). Every fixed leaf has degree 3 there (its own center and the matching neighbor in each of the other two fixed branches); a fixed center is nonadjacent to fixed leaves in another branch and therefore also has degree 3. The fixed graph is Petersen on 10 vertices. The 19 conjugate order-three subgroups give 19 Petersen graphs meeting only at the root: two distinct such subgroups generate an element of \(C_{19}\) nontrivial on the three 19-branch orbits. They partition the 57 first neighbors into 19 triples and mark 114 distinct leaves. This does **not** exclude the smaller fragment, which lacks a regular Singer cycle on the branches. It produces a concrete Petersen arrangement for testing the remaining 56-slot transports.

**Where the bridge stops.** The two Pell axes select 19 and expose a symmetric construction that fails on both sides. The tournament witnesses show that 57 itself is not a path-count obstruction. The Moore nonexistence problem still requires eliminating unrestricted charts, and Chan–Pak still requires odd heights outside this sparse norm family.
