# Wrapped negative-twist Pollock menus: exact rank and maximum size

Let \(n=3q+2\ge11\) be odd and put the normalized short and long branch edges for each selected index \(i\in\mathbb Z/n\mathbb Z\) at
\[
 (i,i+1)\quad\text{with sign }-1,\qquad (i-1,i+2)\quad\text{with sign }+1.
\]
A menu is compatible if these edge signs are realized by vertex signs. This is exactly the branch-sign condition of the [vertical Pollock menu theorem](pollock_vertical_growing_menu_signed_graph_20261210/README.md) at negative twist: the short constant \(\chi(-243)=\chi(-3)=-1\), and the long sign is then positive. When \(243a^2=1\) over the field, \(\chi(3)=+1\); together with negative twist this gives the pertinent prime class \(p\equiv11\bmod12\), and the normalized circle has \(n=p\) sites.

**The maximum number of compatible selected sites is \(2q\). For each \(2\le k\le2q\), the exact minimum branch incidence rank is**
\[
                          k+\lceil k/2\rceil+1 .
\]
For \(k=1\) it is 2. Thus wrapping cannot improve the rank of the [optimal nonwrapped \(110\) puncture](slack_seminar_pollock_negative_twist_optimal_puncture_20261210.md). The result also provides a compatibility and rank test for each individual wrapped mask, with no nonwrap assumption. It is a **branch-sign** classification. The dense compatible masks need not occur as simultaneous polynomial values at any field point.

## 1. A circle of signed differences

Use vertex bits \(z_i\in\mathbb F_2\) and differences \(b_j=z_j+z_{j+1}\). The image of the difference map is the even-sum hyperplane, its kernel the constants. The short equations are \(b_i=1\) at the selected indices; since the selection is proper these \(k\) equations are independent. Put \(u_j=b_j+1\) on the missing indices and put \(u_j=0\) on the selected ones. The long and circle equations become
\[
          u_{i-1}+u_{i+1}=1\quad(i\text{ selected}),\qquad
          \sum_{j\text{ missing}}u_j=1 .
          \tag{1}
\]
The second equation uses odd \(n\); dropping it would erase the wrapped obstruction.

No compatible pattern can contain \(111\). Decompose a nonempty \(111\)-free pattern into selected runs of length one or two separated by nonempty missing gaps. A double run pins the two neighboring gap variables to one. A singleton joins its two neighboring gap variables by an edge requiring opposite bits. A missing gap of length one gives a shared variable to its two boundaries; a gap of length two gives two separate boundary variables; a gap of length at least three additionally gives free isolated interior variables.

Mark a separator \(P\) at each double run, and \(G\) at each gap of length at least two. The intervals on the circle between successive separators are paths of gap variables, linked by the singleton runs. The root cases with no separator would force strict cyclic alternation of selected and missing, impossible on an odd circle. A path with \(\ell\) singleton edges has \(\ell+1\) variables, pinned at an end exactly when the boundary separator is \(P\). A \(PP\) path is locally consistent iff \(\ell\) is even. All other paths are locally consistent. A free \(GG\) path can alter the sum in (1) iff \(\ell\) is even, because switching its solution changes all \(\ell+1\) bits. An isolated interior gap variable can always do so. Write \(\delta=0\) if either free adjustment exists and \(\delta=1\) otherwise. If \(\delta=1\), after the local checks the total is determined: a pinned path contributes \(\lfloor\ell/2\rfloor+1\) ones, and a \(GG\) path has odd \(\ell\) and contributes \((\ell+1)/2\). Compatibility then requires this total to be odd.

Let \(b\) be the number of double runs, \(s\) the number of singleton runs, \(t\) the number of \(G\) separators, and \(x\) half the number of mixed \(PG\) or \(GP\) intervals in the separator word. Thus \(k=2b+s\). The long row rank in the unconstrained gap space is the number \(s\) of path edges plus the number of pinned paths. There are \(b-x\) paths of type \(PP\) and \(2x\) mixed paths, so this rank is \(s+b+x\). Restricting to the even-sum homogeneous space loses one rank exactly when the circle parity is already in the long row span, namely when \(\delta=1\). Adding the short rank gives the exact formula
\[
                              r=k+s+b+x-\delta .          \tag{2}
\]
In particular, the quotient retains not just long row rank but the sidecar that says whether a free component can repair parity on the original circle.

## 2. Sharp rank for every size

First, at most \(2q+1\) sites can avoid \(111\), because the number of gaps is at least the number of selected runs, and the latter is at least \(\lceil k/2\rceil\). Equality at \(k=2q+1\) would have one singleton, \(q\) doubles, and all gaps of length one. Its singleton joins two pinned-one gap variables and is incompatible. Thus \(k\le2q\).

For the rank lower bound, suppose \(k\ge2\). If \(b=0\), formula (2) gives \(r-k=k-\delta\), which suffices for \(k\ge4\). For \(k=2,3\) and \(b=0\), \(n\ge11>3k\) guarantees a gap of length at least three, so \(\delta=0\) and the bound holds. For \(b>0\), put \(j=\lfloor k/2\rfloor\). The excess \(r-k\) is \(j+\lceil s/2\rceil+x-\delta\).

* For even \(k\), \(s\ge4\) already pays the required excess \(j+1\). If \(s=2\) and \(t>0\), then \(x\ge1\) pays it. If \(s=2,t=0\), all gaps have length one, which would give \(n=3j+1\), not \(2\bmod3\). If \(s=0\), then \(b=j\), and \(k\le2q\) forces \(t>0\). The only way to miss \(j+1\) is \(x=\delta=1\). Without any singleton, \(\delta=1\) disallows a free path and any gap longer than two, hence \(t=x=1\) and again \(n=3j+1\).
* For odd \(k\), \(s\ge5\) pays the required excess \(j+2\). If \(s=3\), the only possible failure is \(x=0,\delta=1\), which forces \(t=0\). But with no \(G\), every path is \(PP\); their lengths cannot all be even when \(s=3\). If \(s=1\), compatibility likewise forces \(t>0\), so \(x\ge1\). The only possible failure is \(x=\delta=1\). Then there are no gap interiors, and each of the \(t-x\) unpinned paths requires at least one singleton (its length is odd). Hence \(t\) is 1 or 2. All gaps have length at most two, so \(n=3j+2+t\), impossible modulo 3.

For equality when \(k=2j\), use \(j\) double runs, with all but one gap length one and the exceptional gap absorbing the surplus. Its length is \(n-3j+1\ge3\), so \(\delta=0\), \(x=1\), \(s=0\); (2) gives \(r=k+j+1\), and all local paths are compatible. This attains \(2q\) at \(j=q\). When \(k=2j+1\le2q\) with \(j\ge1\), take a linear \(110\) prefix truncated after one singleton, then absorb the surplus in the closing gap. That closing gap has length at least three because \(n\ge3j+5\); the other gaps have length one. Here \(x=1,\ s=1,\ \delta=0\), and the singleton lies on a mixed rather than a \(PP\) path. Formula (2) gives \(r=k+j+2\) with compatibility. A single selected site contributes two independent branch edges.

For the all-minus word this proves global optimality of the \(110\) rank for the existing trace estimate: its main-to-error condition is governed by \(2^{r}4^k=\exp((7/2)k\log 2+O(1))\). This does not say that the true largest logarithmic existence constant is \(1/(7\log 2)\); it says that wrapping cannot improve that particular rank-based sufficient condition.

The [exact replay](../../04-computation/experiments/pollock_vertical_wrapped_rank_20261210/replay.js) compares the path quotient with a direct signed union-find on the cyclic branch graph. The [phase-height archive](https://github.com/eliottcassidy2000/math/commit/6c0167f5e07271d83fe9dcbb5401011f2f795ac4) suggested recording the retained parity constraint when passing to local coordinates. The [four-harmonic collision clock](https://github.com/eliottcassidy2000/math/commit/c1461dcb54bf1706f808001b7e907dafbf70d6df) suggested separating the wrap address from the local pattern. The [sparse boundary clock](https://github.com/eliottcassidy2000/math/commit/04b348d49b8cc78786502ab06c79f15a7d73cec0) suggested reducing the long equations to the two neighboring missing sites before paying rank.
