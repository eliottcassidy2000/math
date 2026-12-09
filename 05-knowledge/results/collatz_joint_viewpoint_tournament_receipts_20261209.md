# A tournament of viewpoints: joint feasibility and a dated proof for the marked seed

2026-12-09. **PROVED:** a simultaneous Collatz word-comparison graph projects to an empty set, one root, or one arithmetic progression cut by an interval; literal pairwise witnesses admit an exact dated alignment test in the balanced case and a common period with an odd clock in the unbalanced case. **PROVED:** a generated infinite arithmetic family cannot carry a nonzero loop clock on one fixed word chart, and any fixed finite modular approximation can counterfeit a triangle that has no positive lift. **OPEN:** deriving a sufficient set of comparisons for every positive root.

Read the truncated request as asking for the fate of a specified seed, or of the same seed produced by a construction, in the previous Collatz/Chan–Pak discussion. Inheritance: [literal common-future composition and the time-only period rule](collatz_clock_holonomy_20261007.md); [the finite-bank integer translation compiler](collatz_finite_bank_certificate_20261007.md); [native successor blocks and sign](collatz_successor_holonomy_20261014b.md); [physical same-seed height](collatz_same_seed_area_unit_contacts_20261209.md); and [the eight-case comparison](eight_cases_moore_chanpak_collatz_20261209.md). The new objects are the exact joint root set, the earliest alignment forced by a whole balanced comparison graph, and the integrated second clock. The old time-charge certificate is used, not claimed as new.

## 1. Compare named viewpoints, not independent samples

A vertex is a named seed \(x_v\); designate a root vertex \(r\) whose fate is the question. An edge \(u\to v\) carries **two** witnessed prefix words and the equality
\[
 T^{a_e}(x_u)=T^{b_e}(x_v).
\]
Here \(T(x)=x/2\) or \((3x+1)/2\), with the input parity at each step part of the witness. The edge's orientation chooses a reading, not a claim of descent. Reverse the reading by swapping the sources and both words. An unobserved pair is not an observed nonmerge; it must be left unmarked. If every pair is observed, any choice of edge orientation gives a tournament with carried relations, and every triple then offers a consistency test. The tested triangle uses the signed edge labels whether its arrows are cyclic or transitive.

Using only the path counts, degree histogram, or orientation erases the matters at issue: who met whom, at which two ages, and under which legal words. Conversely a single comparison that joins the marked root to a smaller seed is already useful to a least-counterexample proof, even if the marked root has grown at every observed step. For a specific seed rather than a least counterexample, the smaller seed must be known to reach 1 for this to certify its fate.

## 2. Exact joint feasibility for a generated or predetermined root

For each edge let the two specified affine word maps be \(F_{u,e},F_{v,e}\). A shortcut word of length \(a\) with \(c\) odd steps gives \(F(x)=(3^c x+C)/2^a\), together with a unique guard \(x\equiv \rho \pmod {2^a}\). Empty words are allowed. The edge forces the exact rational relation
\[
 x_v=L_e(x_u),\qquad L_e=F_{v,e}^{-1}F_{u,e}.
\]
All slopes are positive, and all coefficients lie in \(\mathbb Z[1/6]\). For a finite connected comparison graph choose a spanning tree and propagate the relations from \(x_r=n\). This gives \(x_v=\alpha_v n+\beta_v\), with every \(\alpha_v>0\). Then the complete root test consists of:

1. **Non-tree equalities.** Substitute each propagated label into each unused edge equation. Each is affine linear in \(n\): it is an identity, a contradiction, or pins one rational candidate. Different pinned roots are a contradiction.
2. **Physical word guards and integrality.** For each endpoint word require \(x_v\equiv\rho\pmod{2^a}\) as an integer. If \(x_v=(A_v n+B_v)/D_v\) with integer coefficients and \(D_v>0\), this is exactly
   \[
     A_v n+B_v\equiv D_v\rho\pmod {D_v2^a}.
   \]
   Solving one linear congruence gives either no value or a single residue class for \(n\). Generalized CRT intersects all such classes; their reduced moduli involve only 2 and 3.
3. **Height.** Every \(x_v>0\) is an interval constraint in \(n\). Chosen upper bounds \(x_v\le H_v\) or a chosen comparison \(x_v<n\) are interval constraints too. Marked labels are allowed to coincide; if distinctness is required, remove roots of the finitely many resulting affine equalities (or reject an identical pair).

Therefore, before the optional distinctness restriction, the exact set of simultaneous positive integer root labels is **empty, a singleton, or an arithmetic progression intersected with one interval**. These are literal joint conditions, not consistency of independent marginals. Sufficiency holds because the exact parity guards make the word formulas actual iterates. This gives a direct compiler for a user-specified root (evaluate its constraints) and for a generated root (construct a root satisfying the one output set). It does not find the comparison words on its own.

**Example with a genuinely narrowing third viewpoint.** Choose the marked seed \(x\), and two other labels \(y,z\). Impose
\[
 T(x)=T^2(y)\quad(1,11),\qquad
 T(x)=T^3(z)\quad(1,100),\qquad
 T^3(y)=T^4(z)\quad(111,1001),
\]
where parenthesized strings are actual input-parity words. The first two edges give \(y=(2x-1)/3\), \(z=4x+1\), and their guards give \(x=5+6t\) for \(t\ge0\). The third equality is algebraically implied; its stronger guards insist that the first rendezvous \(T(x)=8+9t\) be odd. Thus all three viewpoints give exactly
\[
 (x,y,z)=(11+12s,\ 7+8s,\ 45+48s),\qquad s\ge0.
\]
Here \(y<x\) is a genuine alternative source for every member of the family. The two observed moves of \(x\) both grow: \(x\mapsto17+18s\mapsto26+27s\). The certificate is a smaller-source join, not a disguised visible descent. The novelty is the simultaneous guard calculus, not an assertion that this particular residue class was previously untreated.

## 3. Two clocks and precisely when the whole comparison system aligns

Let \(O_v(t)\) count odd sources before time \(t\) on the trajectory of \(x_v\). Along a checked edge record
\[
 d_e=a_e-b_e,\quad k_e=O_u(a_e)-O_v(b_e).
\]
The gain on the rational seed transformation \(L_e\) is \(3^{k_e}/2^{d_e}\). A closed walk sums these pairs. A nonzero pair forces the composite's slope to differ from 1, by unique factorization: a checked cycle can then support at most one rational root in that word chart. In particular no infinite generated arithmetic family with these fixed edge words has a nonzero clock around a cycle. Even for zero clock the intercept and the physical guards in Section 2 still matter.

**Balanced dating.** If the time sums \(d_e\) around all cycles vanish, choose potentials \(\theta_u-\theta_v=d_e\). Edge \(e\) becomes valid at common date
\[
 h_e=a_e-\theta_u=b_e-\theta_v
\]
and stays valid at every larger date. At date \(h\), observer \(v\) reads \(T^{h+\theta_v}(x_v)\) if its age is nonnegative. The comparisons force precisely the connected-component equalities of the active graph \(h_e\le h\), at that date, insofar as only the supplied equalities and their forward shifts are used. For necessity in this precise sense, construct formal symbols \((v,t)\) and quotient by the given identifications and their forward translates. Every such move preserves \(t-\theta_v\), and at a fixed value of that date the generating moves are exactly the active edges. Thus using all edges gives a bottleneck connectivity test, not a choice of one favored path through the group. The earliest date for a whole group to be synchronized **by these receipts** is the minimum, over spanning trees, of their largest \(h_e\) (and ages must exist; incident active edges already enforce this). With a trusted observer and a marked root, the earlier threshold is the minimum bottleneck over just paths joining the two.

In a true balanced bank the odd-count differences also balance: advance all observations to a common date and take the differences of their actual cumulative odd counts. This shows why time agreement without the other labels or their guards is only part of a verification.

**Unbalanced dating and a marked descent test.** In general choose a spanning tree and propagate both \(\theta_u-\theta_v=d_e\) and \(\kappa_u-\kappa_v=k_e\) on that tree. Pick \(H\) at least as large as both \(a_e-\theta_u,b_e-\theta_v\) for every edge. At the tree-aligned date all sources reach one point \(Y\). An unused edge has defects
\[
 (\delta_e,\eta_e)=
 (d_e-(\theta_u-\theta_v),\ k_e-(\kappa_u-\kappa_v)).
\]
Shift both sides of its equality until the **earlier** of its two normalized dates is \(H\); one side is then at \(Y\), the other at \(T^{|\delta_e|}(Y)\). If \(\delta_e=0\), \(\eta_e=0\) is necessary. Otherwise \(Y\) is periodic with period dividing \(|\delta_e|\), and the number of odds in those \(|\delta_e|\) steps is \(\operatorname{sgn}(\delta_e)\eta_e\). This second claim follows by subtracting the aligned cumulative-odd differences from the counts read at the shifted edge. All nonzero defect vectors belong to the same rank-one rational line, and the normalized odd counts on its positive-time side agree. Writing \(g=\gcd|\delta_e|\), the minimal period divides \(g\); \(Y\) is fixed by \(T^g\), and its odd count \(q\) in those \(g\) steps is determined by that common ratio. The same earlier tree date works for every edge; neither the original root nor the trusted observer is silently replaced by a new seed.

For a positive \(g\)-periodic block with \(q\) odd inputs,
\[
 2^g=\prod_{\substack{\text{odd }x\\\text{along the block}}}(3+1/x).
\]
Thus if \(n=x_r>1\) and \(2^g>(3+1/n)^q\), at least one orbit site in the periodic block lies below the **original** \(n\). It is reached by at most \(H+\theta_r+g-1\) shortcut steps. If \(2^g>(10/3)^q\), the block must actually visit 1. This provides a quantitative same-source discharge from a global bank, not just periodicity. A sharper check when needed: for each candidate minimal period \(d\mid g\) with \(p=qd/g\) integral, bound the product over its \(p\) distinct odd sites by the product over the \(p\) smallest odd nonmultiples of 3 at least \(n\). All cycle sites after their odd predecessors are units mod 3, so this is a valid relaxation. If each such candidate fails the product test, there is no periodic survivor at height \(n\). None of these tests manufactures the required nonzero defects or a smaller-source edge for an arbitrary seed.

## 4. Why a tournament of congruences can still give the wrong fate

Consider three proposed viewpoints in a triangle with each edge imposing the actual odd formula \(T(x_u)=x_v\). Each edge is individually possible on infinitely many positive labels, and any two of the edges are jointly possible. The full cycle would have clock \((3,3)\) and its only rational fixed point is \(-1\); it has no positive lift. Yet for **any** finite modulus \(2^A m\) with \(m\) odd, choose three distinct positive labels all \(-1\bmod 2^{A+1}m\). Every edge is then correct modulo \(2^A m\), with the right actual parity bit, and the three modular comparisons claim the same counterfeit winding. This is not a rare loss of a boundary sign; it persists at every bounded precision if the positive labels can change with the precision. Keeping the root fixed restores the precise divisibility tests in Section 2 and exposes the bad lift.

For Chan–Pak the analogous distinction is between a complete group of legal physical comparisons and a tournament of certificates with the source/endpoint seams erased. The [exact marked packing versus ordinary count](moore_chanpak_inverse_20261129/NEIGHBORHOODS.md) and the [two-prime-lane reduction](../../01-canon/theorems/THM-4094-hamiltonian-matching-deficit-and-two-prime-lane-completeness.md) are instances of that distinction, not deductions from this Collatz compiler. The proof principle furnished here is to require **one assignment** to all named observers, then use every comparison to test or discharge that assignment. The missing step is an actual construction of enough such compatible comparisons for each marked seed, or of physical tournaments for the remaining Chan–Pak targets.
