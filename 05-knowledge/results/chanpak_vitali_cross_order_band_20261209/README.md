# Chan–Pak across orders: exact Vitali-style covers, coarser cycle fibres, and repeatable cross-order windows

This continues the [fixed-short-cycle analysis](../chanpak_odd_cycle_size_fibres_20261209/README.md) and borrows the **aligned holes, not aggregate width** lesson of the [earlier Pollock Vitali patches](../pollock_vitali_four_window_atom_20261203/README.md). Neither a dilated interval nor a nearly full family is allowed to count as a witness.

## 1. The useful short reading is the contribution, not the full ledger

Let \(S(T)\) be the exact Rédei–Berge contribution of all packings with no cycle longer than \(n-3\), including the empty one. Every odd cycle of length at least \(n-2\) intersects every other odd cycle. Thus
\[
 H(T)=S(T)+2L(T),\qquad
 L(T)=
 \begin{cases}
 c_{n-2}+c_n,& n\text{ odd},\\
 c_{n-1},& n\text{ even}.
 \end{cases}
\]
Keep \(S\) fixed and let the internal ledger of shorter packings change. This does not sacrifice the additive meaning of the long cycles. In particular, for order eight the finer ledger is \((c_3,c_5,d_{33},d_{35})\) and
\(S=1+2(c_3+c_5)+4(d_{33}+d_{35})\), where \(d_{ij}\) counts disjoint pairs.

**Exact census.** The order-eight census gives 6,880 isomorphism classes, 6,008 of them strong. Among strong tournaments:

* With the full short ledger fixed, the largest consecutive odd interval (across all ledgers) has length **five**, namely \(505,507,\ldots,513\) at ledger \((18,62,29,20)\). The corresponding maximum at order seven is **seven**. Thus the strongest version of monotone window widening already fails at this first step.
* With only the short score fixed, \(S=241\) gives the fifteen consecutive odds \(325,327,\ldots,353\). This genuinely widens the interval without changing the unit contribution of a long cycle.
* Neither 105 nor 145 lies in a nontrivial full-ledger interval at order seven or eight. In contrast, the order-eight short-score chart \(S=87\) covers \(105,107,109,111\), and \(S=113\) gives \(143,145\), attaching the latter gap directly to the earlier order-seven \(131,\ldots,143\) band.

The replay generates isomorphism classes by adjoining one vertex to every previous class. It sorts invariant colour classes by outdegree and iterative directed-neighbour refinement, then minimizes the orientation string over permutations within the resulting groups. It computes the odd cycle counts on actual boards. Thus the width-five conclusion is exhaustive at order eight, not a large-sample inference.

## 2. Actual cross-order covering, not a dilation argument

All intervals in this note are on the odd integer ladder. At the leftmost uncovered point, choose the available interval containing it whose right endpoint is furthest to the right. There is an exchange proof: the first interval of any completion can be replaced by this one without losing any point to the right of the leftmost uncovered point. Iteration minimizes the number of intervals in that finite interval cover. Two endpoints that differ by two abut and leave no missing odd integer.

Applied to *nontrivial* fixed-short-score intervals at orders seven and eight, the exact rule gives **44 intervals covering every odd count from 59 through 575**. An initial part illustrating the cross-order joins is
\[
[59,63]_8,\ [65,71]_7,\ [71,79]_7,\ [81,83]_7,\ [85,91]_8,\
[93,103]_7,\ [105,111]_8,\ldots,[131,143]_7,\ [143,145]_8 .
\]
The subscripts are tournament orders. This is not a new finite record for the unconstrained spectrum. It demonstrates that interval supports conditioned on the *right* short reading can protect a full band while shifting orders. A measure-theoretic Vitali selection can bound covered length after dilating intervals; those added points do not come with tournaments. The exact analogue here is a no-gap certificate or a proof that every common hole is resolved.

## 3. A physical overlap across arbitrarily large adjacent orders

The same full short score need not survive growth. For a recursive handoff, use three **different** marked registers: deletion count \(K\), number \(Q\) of two-slot covers with the second slot starting at the apex (first slot may be empty), and number \(E\) of Hamiltonian paths ending at the apex. A right attachment with binary digit \(d\) changes them as
\[
 Q'=2Q-Kd,\quad E'=Kd,\quad H'=H+d(Q-E),\quad K'=K.
\]
Here digit 1 adds a vertex beaten by the deletion but beating the apex; digit 0 is an ordinary new sink. These are the [prior exact tagged transitions](../chanpak_tagged_residue_and_height_20261209/README.md). Only \(K,Q,E\), not the other three registers, need agree to translate an entire bank by any common right word.

The following two **strong seeds of different orders** share \((K,Q,E)=(25,171,19)\):

| deletion order | deletion mask | apex out-mask | total order | \(H\) |
| ---: | ---: | ---: | ---: | ---: |
| 6 | 150 | 12 | 7 | 139 |
| 7 | 38 | 66 | 8 | 141 |

Bits in each deletion mask reverse increasing lexicographic comparison pairs. One right 1-digit adds 152 to both counts and then \(E=25\). A string of \(k\) ones gives
\[
 H_- =146\,2^k-1,\qquad H_+ =146\,2^k+1
\]
on orders \(7+k\) and \(8+k\) respectively, for every \(k\ge1\). Each 1-step preserves strength: the old strong tournament reaches the new vertex through its nonempty deletion, and the vertex returns to the apex. This provides unbounded exact adjacent-order windows, but does not prove their shorts remain fixed, or that their centers cover intervening heights.

There is also an obstruction to finding the two sides by varying *one* seed's tail while still demanding the same continuation. After \(k\) digits of value \(A\), \(Q'=2^kQ-KA\); the value uniquely determines the word at fixed \(k\). When \(Q>2K\), the \(Q'\) ranges at different lengths are disjoint. Thus the displayed matched states genuinely come from changing the core; just trying a different continuation of one state cannot produce them.

## 4. A wider algebraic covering test that allows imperfect banks

A further route uses the [ordered-apex join law](../chanpak_cube_two_ended_seam_20261209/README.md). On the left keep only \((K_1,Q_1,E_1)\) fixed; on the right keep the dual \((K_2,R_2,S_2)\) fixed. This suffices: the join's other terms depend only on these values, while its variable parts are \(K_2H_1+K_1H_2\). Hence independent half-offset sets \(A,B\) in the two physical banks give \(aA+bB\), \(a=K_2,\ b=K_1\). If the two input tournaments are strong, identifying their apex and ordering the exclusive vertices still gives a strong output.

Here is a finite exact Vitali-style widening criterion. Suppose \(\gcd(a,b)=1\), \(A\subseteq[0,U]\cap\mathbb Z\), \(B\subseteq[0,V]\cap\mathbb Z\), and at most \(D\) positions in total are missing from the two boxes. Put \(G=(a-1)(b-1)\). If
\[
 U\ge b-1+bD,\qquad V\ge a-1+aD ,
\]
then **every integer** in \([\,G+abD,\ aU+bV-G-abD\,]\) belongs to \(aA+bB\).

First, for full boxes with \(U\ge b-1,V\ge a-1\), the same assertion with \(D=0\) holds. For \(t\) in the indicated interval choose \(0\le x_0<b\) with \(ax_0\equiv t\bmod b\). If the corresponding \(y_0\) were negative, \(t\le a(b-1)-b=G-1\). Increase \(x\) in steps of \(b\) and decrease \(y\) in steps of \(a\). If \(y>V\) still holds at the last possible \(x\le U\), then \(t\ge a(U-b+1)+b(V+1)=aU+bV-G+1\), a contradiction. When the walk first reaches \(y\le V\) it is still nonnegative because \(V\ge a-1\). Second, for the claimed \([G+abD,\ldots]\), apply the full-box result to \(t-abD\) inside \([0,U-bD]\times[0,V-aD]\). Its representation \((x,y)\) yields the \(D+1\) possibilities \((x+jb,y+(D-j)a)\) for \(0\le j\le D\) at height \(t\). Each missing coordinate eliminates at most one. This is the missing alignment step for partial interval banks, not merely a comparison of widths.

The criterion is a *conditional* widening rule. The physical two-point banks do not yet meet its width and coprimality hypotheses at the needed absolute targets. The exact work separates three tasks: use the shorter scalar rather than the full short ledger for fixed-order existence, use the marked registers for repeated handoffs, and prove that some physical comparable charts meet the widening inequalities at every large scale.

Run [the executable census and checks](replay.js).
