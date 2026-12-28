# Two square-sum repairs form a pentagon with one lost coordinate

**PROVED** for the explicit relative-cohomology model and tournament switches below. **FINITE-EXACT** small checks. **OPEN** transfer to the unrestricted Chan–Pak spectrum. No tournament Hamiltonian totals are evaluated.

## The marked switch

Use the [three-component archive](henriksson-square-sum-345-node-to-edge-transport.md) and its [two single-mediator repairs](square-sum-345-ownership-repair-eleven-translation.md). On the first twelve positive labels the square-sum graph is

    A = 10–6–3–1–8        B = 12–4–5–11        C = 2–7–9.

Add the three roots 16,17,18, omitting 13,14,15. Their edges are 16–9, 17–8, 18–7. The two repairs transfer 16 or 18 to B by the marked edges 5–20–16 or 5–31–18. Indeed for b in B and r in {16,18} a mediator m requires (v−u)(v+u)=r−b with b+m=u² and r+m=v². The positive equal-parity factor pairs with m>0 give exactly those two choices. Suppression retains each two-edge certificate. Neither shortcut has a square sum.

**The union of the two repairs and the original has exactly one cycle.** Before suppression it is the heptagon
5–20–16–9–7–18–31–5. After suppression it becomes the pentagon
$$
5\xrightarrow{a}16\xrightarrow{b}9\xrightarrow{c}7\xrightarrow{d}18\xrightarrow{e}5.
$$
Arrows here simply list positions. Keep the nine edges outside this cycle fixed, and omit any two of the five letters. Each of the ten resulting forests has 15 vertices, 12 edges and three components. Exactly six have one root per component. The cuts must remove one edge of each arc $\{a,e\}$ and $\{b,c,d\}$ between roots 16 and 18. Their exchange graph under single substitutions is the triangular prism $K_2\square K_3$.

This is the first structural role of twelve. There are twelve old variables and twelve edges. Label 12 itself remains a leaf of B and becomes observable precisely when B gains a root. Any single absolute reading on B does the same job.

## A common test for entropy, contraction and determinants

For this note take $\mathcal C_F$ to be the relative graph cochain complex of $(F,R)$ with $R=\{16,17,18\}$ pinned to zero. Without that convention the entropy formula in the question needs a definition of its complex. Its only differential is the $12\times12$ signed edge-difference matrix $D_F$ on the twelve free variables. For independent uniform inputs over $\mathbb F_p$ the edge reports have joint Shannon entropy
$$
S(F)=\bigl(12-\dim H^1(F,R;\mathbb F_p)\bigr)\log_2 p.
$$
More generally, on any forest with as many roots as components, these are equivalent.

1. Each component contains a unique root.
2. $D_F$ is unimodular.
3. The real Dirichlet Laplacian $L=D_F^tD_F$ has determinant one.
4. Averaging neighbors with the root values fixed is a strict contraction in some weighted sup norm.

Here and below assume every free vertex has a neighbor for the averaging assertion. An isolated free vertex may instead keep its value. To prove the test, a zero-difference state is constant on each component and vanishes on rooted ones. Thus the nullity and cokernel dimension both equal the number of rootless components. With exactly one root per component, signed integration along paths gives an integral inverse. A rootless component supplies a fixed nonzero difference for the averaging operator $P$, so no strict contraction is possible there. Otherwise every free point has a positive-probability path to absorption. On this finite graph some power of $P$ has all row sums strictly below one. Put $w=(I-P)^{-1}\mathbf1=\sum_{j\ge0}P^j\mathbf1$. Then $Pw=w-\mathbf1$ gives a bound $1-1/\max_i w_i<1$ for the norm $\max_i|x_i|/w_i$. The same bound applies to differences for inhomogeneous root data. This is a Banach contraction test for the *marked problem*.

The determinant expansion also provides a local test. With $d_i$ the full degrees and $U$ the free vertices,
$$
\det L=\sum_{M\text{ matching of }F[U]} (-1)^{|M|}
\prod_{i\in U\setminus V(M)}d_i .
$$
A nonzero permutation term can only have fixed points and disjoint transpositions since any longer cycle would be a cycle of the forest. This statistic detects root ownership. Ordinary graph $H^1(F)$ vanishes for every forest in this family.

## A two-step and a three-step path between the same repairs

Put $x=f(5), y=f(9), z=f(7)$. Choose edge-report signs so that $a=e=x$, $b=y$, $c=y-z$, $d=z$. The fixed reports on the nine other edges and the three free values $x,y,z$ give integral coordinates on the entire state. Here are the five vertices of a switch pentagon.

| chart | omitted | three varying reports | relative defect |
|---|---|---|---:|
| O, original | a,e | $(y,y-z,z)$ | 1 |
| R, repair at 20 | b,e | $(x,y-z,z)$ | 0 |
| T | c,e | $(x,y,z)$ | 0 |
| U | a,c | $(x,y,z)$ | 0 |
| R′, repair at 31 | a,d | $(x,y,y-z)$ | 0 |

Every consecutive step, including R′ to O, exchanges exactly one edge. This is a chosen pentagon in the exchange graph, with additional chords allowed. Compare the two routes R–O–R′ and R–T–U–R′ with the two- and three-associator routes of the [Mac Lane pentagon](https://stacks.math.columbia.edu/tag/0FFJ) and the archive's [marked comparison rule](hardy-nemenyi-marked-pentagon-tournament-compression-forest.md). In both routes retaining a common underlying state permits a path-independent change of coordinates. Specifically, with $x$ carried through O, both maps are exactly
$$
(x,c,z)\mapsto(x,c+z,c).
$$
The long route inserts $b=c+d$, swaps the physical channel $a$ for $e$, then recovers $c=b-d$. The short route without the mark admits *every* output $(x',c+z,c)$ if its steps are composed as relations on reports. There are $m$ such outputs over $\mathbb Z/m$ for each input, including $m=1597^2=2,550,409$. Indeed shifting all four B values by a constant leaves O unchanged and realizes every $x'$. This proves a sharp one-symbol loss. The graph realizes the two lengths and a coherence test. It does not assert a natural associator for a monoidal category of forests.

The singularity matters even though O and R′ are **isomorphic unmarked forests** of type $P_6\sqcup P_4\sqcup Y_5$. The forest R has type $P_6\sqcup Y_5\sqcup S_4$, with $Y_5$ a three-arm tree of lengths 1,1,2 and $S_4$ a claw. For contrast the unsigned matching enumerator $Z_F(u)=\sum_M u^{|M|}$ satisfies
$$
Z_O-Z_R=u^2(1+5u+6u^2+u^3)(1+4u+2u^2).
$$
Only $P_4$ has a two-edge matching among $P_4,S_4$. Thus $Z_O(1)=13\cdot5\cdot7=455$ and $Z_R(1)=13\cdot7\cdot4=364$. This explains the factors 4,5,7,13 directly from the three shapes. No sporadic group action follows. As a determinant check, any skew adjacency $K$ with unit edge signs satisfies $\det(I+tK)=Z_F(t^2)$ by the same transposition argument. Every such unmarked matching test gives the same result on O and R′.

## How much of the missing bit survives tournament isomorphism?

**PROVED.** Use any tournament on the fifteen named vertices, allowing extra fixed vertices. Fix the base orientation of every pair, without ties. Switch a subset $X$ of the first twelve vertices by reversing all arcs crossing its cut, in the sense of [THM-1415, canonical star quotient](../01-canon/theorems/THM-1415-switching-is-the-canonical-star-quotient.md). Each report is whether a named arc changed. A suppressed edge measures the XOR of the two marked changes along its path, equivalently the change on the direct tournament pair. As usual a cut reversal is a sequence of individual arc flips. The report charts are observation choices on these physical tournaments.

In O there are 2,048 pairs of possible states, differing by the switch of $B=\{4,5,11,12\}$, which toggles $4(n-4)$ arcs. The following exact test uses isomorphism invariants only. Let $\Delta_j$ be the parity change in the number of directed $j$-cycles between the two states of a pair.

* For **every odd order**, exactly 1,024 pairs have $\Delta_3=1$. The joint change $(\Delta_3,\Delta_5)$ is uniform on an affine line or the full binary plane.
* For $n\equiv2\pmod4$, triangle parity is unchanged and exactly 1,024 pairs have $\Delta_5=1$.
* For $4\mid n$, both parities are unchanged for all pairs. Equality of these parities still allows different isomorphism classes.

**Proof.** All remaining calculations use $\mathbb F_2$. Let $A$ denote the base adjacency, $s=A\mathbf1$, $t=As$, $\epsilon=\lfloor n/2\rfloor\bmod2$, $b$ the indicator of B and $\ell=s\cdot b$. Write $Q(v)=\binom{|v|}{2}\bmod2$. We use [THM-5132, pentagon theorem](../01-canon/theorems/THM-5132-the-pentagon-theorem-parity-of-five-cycles-by-second-order-scores-and-the-exact-triangle-pentagon-race.md), which gives $c_3=Q(s)+\lfloor n/4\rfloor$ and $c_3+c_5=Q(t)+\lfloor n/4\rfloor$ modulo two. For a switch vector $v$ write $\sigma=\mathbf1\cdot v$ and $A_v=A+v\mathbf1^t+\mathbf1v^t$. Since $\mathbf1\cdot s=\epsilon$, multiplication gives

$$
\begin{array}{c|c|l}
 &s_v&t_v\\ \hline
n\text{ odd}&s+v+\sigma\mathbf1&t+Av+\sigma s+\epsilon v+(v\cdot s)\mathbf1\\
n\text{ even}&s+\sigma\mathbf1&t+\sigma s+\epsilon v+(v\cdot s+\sigma)\mathbf1 .
\end{array}
$$

For odd order the increments at $v\mapsto v+b$ are $b$ and $h=Ab+\epsilon b+\ell\mathbf1$, both even-weight since $A+A^t=J+I$. Polarizing $Q$ against an even vector $u$ gives $Q(w+u)+Q(w)=Q(u)+u\cdot w$. Consequently
$$
\Delta_3=\ell+b\cdot v,\qquad \Delta_3+\Delta_5=Q(h)+h\cdot t_v.
$$
Both are affine functions constant on each pair. The first is balanced. For even order the increments are zero and $h=\epsilon b+\ell\mathbf1$. Here $\mathbf1\cdot t_v=(s_v+\mathbf1)\cdot s_v=0$. Thus
$$
\Delta_3=0,\qquad
\Delta_5=\epsilon(\ell+b\cdot t+\sigma\ell+b\cdot v).
$$
When $\epsilon=1$ the linear coefficient on the twelve free vertices is either $b$ or its complement, both nonzero. This proves the claims.

**FINITE-EXACT.** In increasing transitive order on the fifteen labels, all four joint changes occur 512 times each. Reversing the single arc 4–11 in the base reduces the support to $00,11$, each 1,024 times. These certify both odd-order alternatives. Thus a compressed chart can glue physically different metagraph nodes even with the base fixed. The theorem supplies a diagnostic for the required marks. It leaves open physical realization of prescribed right registers and the common integer quotient.

## Reproduction

Run `python3 04-computation/experiments/torus_forest_pentagon.py`. The [script](../04-computation/experiments/torus_forest_pentagon.py) checks both mediators, all ten omitted pairs, every binary input, signed determinants and unsigned matchings, and all 2,048 switch pairs for each of four bases. Its independent parity checks on selected pairs use traces of the third and fifth powers. A directed closed walk of length 3 or 5 in a tournament cannot have a repeated interior vertex since both resulting closed subwalks would require length at least 3. See the [output](../04-computation/experiments/torus_forest_pentagon.txt).
