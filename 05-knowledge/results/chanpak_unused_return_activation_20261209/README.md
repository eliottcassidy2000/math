# Unused return arcs: an exact path-cover activation

**All-order:** a previously unused comparison can be flipped without losing old Hamilton paths. A two-sided construction gives a reusable operation whose exact counts in the path and cycle dictionaries are
\[
 H'=H(D)+2^{\ell+r}\bigl(P_2(D)+P_2(D-a)\bigr),
 \qquad C'=H(D)+H(D-a).
\]
Here \(D\) is an *arbitrary* nonempty marked tournament, \(a\) is its marked vertex, the two sides have positive widths \(\ell,r\), and \(P_x\) counts covers by \(x\) ordered path slots (empty paths allowed). \(C\) counts directed spanning cycles modulo cyclic rotation. Keeping \(\ell+r\) fixed preserves both displayed outputs, but the split is a genuine new control on the next application. This does not prove a cofinite Hamilton-path spectrum.

## 1. Build and activate the unused arc

Use the reference order \(s,I,D,J,t\), with \(\ell=|I|\ge1\), \(r=|J|\ge1\), and \(I,J\) transitive. Orient comparisons between parts forward, except \(a\to s\) and \(t\to a\). Leave all arcs of \(D\) intact. Call this \(T_0\); reversing just \(s\to t\) gives \(T_1\). Mark \(a\) again after the operation. Both tournaments are strong, since one can concatenate \(t,a,s\), a path in \(I\to(D-a)\to J\), and return to \(t\).

The arc \(s\to t\) is unused. In \(T_0\), the only arc entering \(s\) is \(a\to s\), and the only arc leaving \(t\) is \(t\to a\). So a Hamilton path using \(s\to t\) would have to begin \(s,t,a\) or end \(a,s,t\). The first cannot subsequently visit \(I\), and the second cannot have visited \(J\): the non-boundary remainder \(I\to D\to J\) sends all comparisons in its displayed block order. Thus the flip loses no Hamilton path while making a new return possible. The internal input \(D\) is retained as an induced tournament.

The spanning-cycle reader is immediate: cycles avoiding the flipped arc are exactly those using \(t\to a\to s\) and then a spanning path of \(I\to(D-a)\to J\). They contribute \(H(D-a)\), where \(H(\varnothing)=1\). A cycle using \(t\to s\) corresponds to a spanning path of \(I\to D\to J\); its ends are in \(I,J\), so neither endpoint check at \(a\) can fail. This adds exactly \(H(D)\), not \(|T_1|H(D)\).

## 2. Exact path gain: retain then cancel two boundary terms

Use the [Grinberg–Stanley tournament specialization](https://arxiv.org/abs/2307.05569): a packing of directed odd cycles of length at least three contributes \(2\) per cycle to \(H\), with unused vertices contributing 1. For \(P_x\) the weights are \(2x\) per cycle and \(x\) per unused vertex; this also follows by assigning each odd cycle and unused vertex to a slot.

Write \(E=\sum_{S\ni a} e_a(D[S])H(D-S)\), where \(e_a\) counts spanning paths ending at \(a\) in \(D[S]\). Let \(R\) be the analogous starting reading. Packings avoiding both \(s\) and \(t\) give \(H(D)\). Packings using \(s\) but not \(t\) have a cycle through \(a\to s\), an increasing subset of \(I\), and a path in \(D\) ending at \(a\). For each such \(D\)-path exactly half the \(I\)-subsets have the required parity. The only additional endpoint constraint occurs if the \(D\)-path is the singleton \(a\), in which case odd total size requires a nonempty subset of \(I\) anyway. Thus the contribution is \(2^\ell E\). The mirror at \(t\) gives \(2^rR\). The two boundary vertices cannot lie in separate cycles, since each would require \(a\).

The contributions when both vertices are in the same cycle are as follows.

| Route | Contribution in \(T_1\) |
|---|---|
| \(t\to a\to s\), no \(t\to s\) | \(2^{\ell+r}P_2(D-a)-2H(D-a)\) |
| \(t\to s\) | \(2^{\ell+r}P_2(D)-2^\ell E-2^rR+2H(D-a)\) |

For the first row, cut off the route to leave a path on a subset of \(I\to(D-a)\to J\). Again half the padding subsets give the required parity. The missing arc \(s\to t\) excludes the empty path, giving the subtraction. For the second row, cut at \(t\to s\); the remaining path's \(D\)-part may be empty. If its first vertex is \(a\), at least one \(I\)-vertex is required; failing this costs \(2^r R\). If its last is \(a\), similarly the loss is \(2^\ell E\). The doubly subtracted case is the \(D\)-path consisting of \(a\) alone with no padding, and has the correct odd parity; restore \(2H(D-a)\). The remaining graph always counts via its actual induced Hamilton-path count, so no independence between the two \(D\) endpoint events is assumed.

Summing proves the stated \(H(T_1)\). Before activation, the only both-boundaries case is the first row with no empty-path subtraction, giving
\[
 H(T_0)=H(D)+2^\ell E+2^rR+2^{\ell+r}P_2(D-a).
\]
The triangle \(t,a,s\) disappears in the odd-cycle ledger even though **no old Hamilton path** disappears. The cut dictionary is not entrywise positivity of the odd-cycle expansion.

## 3. The split survives and is readable at the next activation

Put \(k=\ell+r\). For \(x\ge1\), let \(E_\pm,R_\pm\) be the same endpoint-subset sums with \(P_x(D-S)\) as residual weight and, for the subscript \(-\), with sign \((-1)^{|S|}\). The exact slot response is
\[
\begin{aligned}
P_x(T_1)={}&x^{k+2}P_x(D)\\
 &+ x(x+1)^k[P_{x+1}(D)+P_{x+1}(D-a)]\\
 &+ x(x-1)^k[P_{x-1}(D-a)-P_{x-1}(D)]\\
 &+x^{r+1}\big[(x-1)(x+1)^\ell E_+
                    +(x+1)(x-1)^\ell E_-\big]\\
 &+x^{\ell+1}\big[(x-1)(x+1)^r R_+
                    +(x+1)(x-1)^r R_-\big].
\end{aligned}
\]
Here \(P_0(\varnothing)=1\) and \(P_0(U)=0\) for nonempty \(U\). The proof repeats the four classes above with weights: on a padding band of width \(j\), summing selected subsets by parity is \(((x+1)^j\pm(x-1)^j)/2\); the \(x\)'s count the unselected vertices. For a \(D\)-part the signed/unsigned sums \(\sum_S(\pm1)^{|S|}H(D[S])P_x(D-S)\) equal \(P_{x\pm1}(D)\): choose the first slot on \(S\); in the signed sum each odd cycle or singleton assigned to it receives a minus sign, so the summed weights are \(2(x-1)\) and \(x-1\). Likewise
\[
 P_x(T_1-a)=x^{k+2}P_x(D-a)
       +x(x+1)^kP_{x+1}(D-a)-x(x-1)^kP_{x-1}(D-a).
\]
After deleting \(a\), only the \(t\to s\) cycle class remains beyond the untouched part. In particular \(H(T_1-a)=H(D-a)+2^kP_2(D-a)\).

For the singleton input, the first activation gives \(H=1+3\cdot2^k\), \(C=2\), independent of the split. On the same mark the coefficient of the next activation is
\[
 K(\ell,r)=12\cdot2^k+10\cdot3^k-2
        +2^{r+1}(3^\ell-3)+2^{\ell+1}(3^r-3).
\]
From an arbitrarily large common \(k\ge5\), the \(\lfloor k/2\rfloor\) splits \(1\le\ell\le r\) yield that many distinct next counts for *any fixed second width sum*. Indeed, if \(r\ge\ell+2\), letting \(d=r-\ell-1\), the difference \(K(\ell,r)-K(\ell+1,r-1)\) divided by \(2^\ell(2^d-1)\) is \(2\cdot3^\ell(3^d-2^d)/(2^d-1)-6>0\), except for \((\ell,r)=(1,3)\). At \(k=6\), three first boards all have 193 paths and 2 cycles. With two second padding singletons, the next counts are **36,257, 35,681, 35,489**. The carried information is physical and cannot be recovered from just \((H,C,\text{order})\).

## 4. Comparison to a single feedback vertex and the cycle compiler

This specializes to a sharp unused-arc rule. On a strong transitive spine with one apex, the word of contacts starts with 1 and ends with 0 (otherwise the first spine vertex is a source or the last a sink). Every apex arc and consecutive spine arc lies on a Hamilton path. Any other forward spine arc except first-to-last also lies on one: put its skipped interval in the other increasing run. If its tail is not first, place the arc before the apex and start the other run at the first spine vertex. If its head is not last, place it after the apex and end the other run at the last spine vertex. These constructions can put all remaining vertices in the other run, except the necessary before-apex terminal or after-apex initial anchor. For the first-to-last arc, a path using it has the apex on one side and all internal vertices on the other. It is unused exactly when the second spine contact is 0 and the penultimate is 1.

In particular the word \(1\,0^\ell W1^r\,0\) exposes the activation with \(D\) the one-apex tournament of word \(W\). The empty word gives \(1+3\cdot2^{\ell+r}\); \(W=10\) gives \(3+2^{\ell+r+4}\), while the cycle count stays 4. This is a sparse infinite family, not evidence of an exact selector. The shift is at least 4 when the first-to-last arc is unused: with all intermediate vertices on either side of the used new return, the two distinct eligible boundary bits already give four new paths (each of the two placements of the apex gives an indexed path with an empty outer run and an indexed one with nonempty outer run). The full path gain is not the unit gain of the [binary cycle compiler](../../../session212/cycle-bridge/PROOF.md).

The reusable operator goes beyond merely mapping every integer to a cycle count. It keeps the inner tournament, preserves the old Hamilton paths on the pre-activation board, and permits control at a later scale. But its new coefficient still has a quantitative constraint: \(P_2(D)+P_2(D-a)\) is divisible by 4 once \(|D|\ge3\), since \(P_2\) of a tournament of order at least two is a sum of a transitive term \(2^n\) and pack weights each containing a factor 4. Every iteration at positive widths then preserves the residue of \(H\) modulo 16. Thus more general readers are needed for full coverage; no independent base-case or density argument here determines the required absolute coefficient.
