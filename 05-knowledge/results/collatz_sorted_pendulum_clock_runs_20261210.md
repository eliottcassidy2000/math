# Sorted pendulum orders close the multiclock Collatz run problem

This evaluates the signed-cycle minimum in the [multiclock Collatz run theorem](collatz_multiclock_minimum_runs_20261210.md) by sorting, with no subset search. It also decides the minimum across **all** optimal omitted spectra at a singly even clock. As in that theorem, this concerns primitive positive homogeneous endpoint staircases; it makes no assertion about convergence of actual Collatz orbits.

Write the clock weights as \(v_i=1/2-1/p_i\), and sort any list of them increasingly as \(x_1,\ldots,x_d\). Define
\[
 P(x)=x_{d-1}x_d+\sum_{i=1}^{d-2}x_ix_{i+2},\qquad
 C(x)=P(x)+x_1x_2
 \quad(d\ge2),
\]
and \(P(x)=0\) for \(d\le1\). A two-vertex cycle counts its two parallel edges. For a prescribed spectrum with \(c\ge2\), the exact minimum runs of each color, in **every** feasible direction, is \(m(3c/4-S)\), where
\[
 S=
 \begin{cases}
 C(x),& \text{all pure with \(c\) even, or all twisted with \(c\) odd},\\
 C(x)-2x_1x_2,&\text{all pure with \(c\) odd, or all twisted with \(c\) even},\\
 P(x_{\rm pure})+P(x_{\rm twist}),&\text{both types occur}.
 \end{cases}                                                    \tag{1}
\]
Thus the finite optimal-schedule calculation costs only a sort and a sum of products. In the mixed case put each type in a contiguous block. In an all-one-type cycle use the pendulum edges
\[
      (1,2),\quad (c-1,c),\quad (i,i+2)\quad(1\le i\le c-2).
\]
If the signs are frustrated, put the positive signed product on \((1,2)\). No other positive product is necessary.

## Two sorted distance lemmas

For ordinary cycles, maximizing the sum of edge products is the same as minimizing the sum of squared edge lengths: twice the sum of vertex squares is fixed. Write \(d_i=x_{i+1}-x_i\ge0\) for the sorted gaps. For an edge whose endpoints straddle a cut at \(i\), say that it crosses gap \(i\). The coefficient of \(d_i^2\) in the distance sum counts crossings of this cut, and that of \(2d_i d_j\) counts common crossings. Every cut is crossed at least twice. Every adjacent pair of cuts is crossed in common by at least one edge: the sum of its individual crossing counts minus twice the common crossing count is the degree, two, of the intervening vertex. All other common-crossing counts are nonnegative. The pendulum cycle attains every one of these coefficientwise lower bounds: two crossings at each cut, one at each adjacent pair, and none for nonadjacent pairs. Thus the maximum product sum is \(C(x)\). The same argument after adjoining a zero vertex computes the optimal path: discard the dummy's two incident zero products from its pendulum tour to get \(P(x)\). In particular one can take the two smallest vertices as path endpoints.

For a frustrated cycle the best sign assignment on any fixed order leaves just one positive product. Remove that edge, with endpoint values \(a,b\), to obtain an ordinary path. Maximizing the products on ordinary edges minus \(ab\) now amounts to minimizing
\[
           \sum_{\text{path edges}}(x_i-x_j)^2+(a+b)^2 .
\]
Adjoin the gap \(d_0=x_1\), and for each gap let \(m_i\) count the two endpoints strictly above it in the index order; in particular \(m_0=2\). The last length is \(\sum m_i d_i\). If \(N_i\) and \(N_{ij}\) are ordinary path crossing and common-crossing counts, the new coefficients are \(N_i+m_i^2\) and \(N_{ij}+m_i m_j\). For a genuine gap \(i\ge1\), \(N_i\ge2\) when the endpoints are on the same side and \(N_i\ge1\) when they are on different sides. Thus \(N_i+m_i^2\ge2\). Consecutive genuine gaps have common coefficient at least one: if both \(m\)'s are zero, use the two crossing counts and the intermediate degree two; if both are nonzero their product suffices; in the remaining case \(m\) decreases from one to zero, the intermediate vertex is an endpoint of degree one, and the crossing counts are at least one and two. At gap zero the square coefficient is four and the coefficient for \(2d_0d_1\) is at least two, since at least one endpoint is above the first genuine gap. Other mixed coefficients are nonnegative.

The pendulum with its edge \((1,2)\) removed attains all these lower bounds simultaneously. Indeed the endpoints are \(x_1,x_2\), the only genuine cut whose path crossing count falls is the first, and its crossing count falls from two to one with \(m_1=1\). The removed edge crossed no pair of cuts. Thus the optimal signed saving is \(C(x)-2x_1x_2\), even if some weights vanish. This avoids assuming without proof that an optimum of the ordinary objective also minimizes the frustrated penalty.

In the Collatz signed cycle, frustration occurs exactly when the product of the given edge signs disagrees with the product of all desired negative signs. This gives the first two lines of (1). For mixed types there is no sign obstruction on any maximal monochromatic path; choose all its signed products negative. Disconnected paths of the same type can be concatenated, adding nonnegative products. Therefore the separate best path sums bound every mixed order, and putting the two sorted optimal paths in two blocks attains that bound.

## Across spectra: fold every odd clock

Suppose \(2\parallel m\) and there are \(k\ge2\) distinct odd full prime-power factors. Let \(x\) be their sorted strictly positive weights. If all are twisted, the saving is \(C(x)\) for odd \(k\) and \(C(x)-2x_1x_2\) for even \(k\). A mixed spectrum also has \(c=k\). Concatenating its two type paths gives
\[
          P(x_{\rm pure})+P(x_{\rm twist})\le P(x)-x_1x_2,
\]
since the added edge joins two distinct positive weights and contributes at least \(x_1x_2\). The right side is \(C(x)-2x_1x_2\). This proves that twisting all the clocks is optimal even in the frustrated even case. If \(k\ge3\) the mixed bound is strict in the even case too: equality would require that the merged optimal ordinary path contain edge \((1,2)\). For distinct positive weights every optimal ordinary path comes from the pendulum cycle on the list with the dummy zero (all gaps are positive, so each adjacent-cut bound and each zero distant-crossing bound is sharp). That path does not contain \((1,2)\) for \(k\ge3\). For \(k=2\) the mixed and all-twisted savings are both zero.

With no twist, the clock 2 contributes an extra slot of weight zero. The saving in that \((k+1)\)-cycle is \(C(0,x)=P(x)\), whether it is frustrated or not. The cost of the extra slot is \(3m/4\), while any loss from frustration in the all-twisted choice relative to \(P(x)\) is at most \(mx_1x_2<m/4\). Hence the all-pure spectrum is strictly worse. The case \(k=1\) is the earlier distinct formula \(q+2\) with \(m=2q\), attained by the folded clock. In particular, for every singly even clock with at least three odd factors, the all-twisted omitted spectrum is the **unique** optimum by run count among the maximum-degree spectra.

The [exact replay](../../04-computation/experiments/collatz_pendulum_cycle_order_20261210/replay.js) compares 706,905 cyclic orders on 463 finite weight boards against all four product formulas, including zeros and ties. [S217's construction limits](../../00-navigation/S217.md) suggested isolating run count from word length; [S248's weighted spectral invariants](../../00-navigation/S248.md) suggested moving the sign boundary into an exact energy; and [S269's port bookkeeping](../../00-navigation/S269.md) suggested retaining the two endpoints when cutting the cycle.
