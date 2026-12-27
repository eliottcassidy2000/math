# Recovering 95 matching tables from a real projection

**PROVED.** Fix any labelled four-branch chart in [the projector problem](../moore57_six_20261227/PROJECTOR.md). Take *any* real rank-1,452 orthogonal projection in its 2,695-dimensional space giving zero diagonal blocks for $L$. Number the 53 exterior branches in any order. In the following deletion order, at a stage with $k$ exterior branches left, omit tests on up to the indicated number of tables between the next branch and later ones.

| $k$ | Tables omitted at that branch | Total possible |
|---|---:|---:|
| 53 down to 29 | 1 | 25 |
| 28 down to 20 | 2 | 18 |
| 19 down to 6 | 3 | 42 |
| 5 down to 1 | all remaining | 10 |

If the other tables are binary, all the omitted tables are binary too. In particular **1,283 of 1,378** exterior tables suffice in this pattern. They uniquely determine the other 95 by real linear systems. This does not say that 95 arbitrary omissions work. No condition on the permutation groups or the rank modulo 71 is needed. The theorem does not assume that a graph completion exists.

There is a second version with inequalities only. If **all negative entries** of $L$ are confined to the square on any five exterior branches then there are none, and the projection gives a completion. The projection itself is still a nonlinear constraint.

## Which observations can be trusted

Write $X$ for the full leaf matrix. It is real symmetric with zero diagonal blocks, row and column sums one on each off-diagonal block and
$$
 X^2+X=56I+J-I_{57}\otimes J_{56}.
$$
Thus each row has squared norm 56. If a row has only nonnegative entries, each of its 56 parts has squared norm at most one, with equality only for a unit coordinate vector. In particular every branch with nonnegative rows is **clean**, meaning that all incident tables are permutations. The four selected branches are clean at the start.

Take $s$ clean branches. Each of their $56s$ leaves sees one slot in every other branch. A pair of slots from different remaining branches occurs together in at most one such observation. Indeed two observing leaves would have two common neighbors, impossible by the real equation on their binary rows. This also holds for observing leaves in the same branch.

Fix a row at a branch outside the clean set. Suppose only $b$ parts of that row are undetermined, the others being unit vectors. On the $b$ parts write $y=(y_1,\ldots,y_b)$, each of sum one, and let $v_i=\|y_i\|^2$. Thus $\sum v_i=b$. Let $A$ be the $56s$ by $56b$ observation matrix on those $b$ branches. The Moore equation against the clean rows gives
$$
 Ay=f,\qquad f\text{ integral}.
$$
The entries of $f$ are one minus the direct and already known two-step counts. We will allow negative counts in this difference unless stated otherwise.

On branch contrasts the diagonal Gram blocks of $A^tA$ are $sI$, and the off-diagonal ones are the negatives of the missing-pair matrices. Each of the latter has row and column sums $h=56-s$ and norm at most $h$. Therefore
$$
 A^t A\ \succeq\ (s-(b-1)h)I
$$
on contrasts. For the choices below the lower bound is positive. This proves uniqueness given the block sums. It also makes the real kernel exactly the branch constants of sum zero. The inverse after subtracting block means uses a Neumann iteration of ratio at most $(b-1)h/s$.

## An inequality for one slot

Take $b\ge2$, $d=b-1$, and a slot in part $i$ of value $x$. Replace $x$ by $r=x-m$ for any integer $m$. On each observation through the slot the other $d$ values sum to $n-r$ for an integer $n$. Write $c$ for the sum of these $s$ integers. No partner slot occurs twice. The unused $dh$ slots in other parts have sum $d-c+sr$. Cauchy's inequality and $n^2\ge n$ yield
$$
 d(b-v_i)\ \ge\
 c(1-2r)+sr^2+\frac{(d-c+sr)^2}{h}
 \ \ge\ 56r(1-r)-2dr+d-h/4.                         \tag{1}
$$
The second inequality minimizes the quadratic over all real $c$. This retains the missing slots, even when their individual labels are unknown.

## Up to three parts

One part is immediate from any clean branch since all its slots are individually observed. Integrality and equality of the row sum and squared norm force binary entries, by $n(n-1)\ge0$ on integers.

Use exactly $(b,s)=(2,29)$ or $(3,38)$ when necessary, discarding extra clean branches. Take $r$ to be the nearest-integer remainder in $[-1/2,1/2]$. Write $p(r)$ for the last expression in (1). Applying (1) at $r$ and $r+1$, with $v_i\ge0$, gives
$$
 \begin{array}{c|c|c}
 b&s&\text{allowed remainder}\\ \hline
 2&29& |r|<1/4\\
 3&38& |r|<3/10 .
 \end{array}
$$
Indeed for the positive bound $a$ in the table, $p$ exceeds $db$ at $a,1/2,1-a$, hence throughout $[a,1-a]$ by concavity. On each observation the sum of remainders is an integer of magnitude below one. Thus $Ar=0$ and each part has constant remainder.

Let $z=y-r$ and let $m_i$ be the integer sum of $z_i$. Subtracting the mean shift in each part shows
$$
 \|z\|^2=b+\sum_i(m_i-1)^2/56,\qquad \sum_i m_i=b .
$$
Since $|y_j|\ge(7/10)|z_j|$ in slot notation, $\sum |m_i|\le\|z\|^2\le300/49<7$. Hence $\sum(m_i-1)^2=\sum m_i^2-b<56$. It is divisible by 56, so it vanishes. This gives integrality and then binarity.

At each stage all earlier branches are clean by induction, so there are at least $57-k$ clean branches. This proves the first three lines of the table, including the transition to five remaining branches.

## Four parts at the last five branches

Take all $s=52$ clean branches and leave all four parts of the row free. Now $f$ is binary. A repeated known two-step route to an observing leaf would give two distinct clean intermediates having both ends as common neighbors. A direct edge and a known two-step route would give two adjacent clean leaves with a common neighbor. Both are impossible.

Here $d=3,h=4$. Apply (1) directly to $x$, without rounding. Each slot in part $i$ is either small or large, meaning
$$
 x\le l(v_i)\qquad\text{or}\qquad x\ge 50/56-l(v_i),
 \quad l(v)=\frac{50-\sqrt{260+672v}}{112}.
$$
Thus a large entry exceeds $0.59$. Also **every** entry exceeds $-0.182$. To see the latter for $x\le-0.182$, in the first expression of (1) take $r=x$. Its minimizing $c=56x+1$ is negative, but now $c\ge0$. At $c=0$ the lower bound $52x^2+(3+52x)^2/4$ exceeds 12 and increases as $x$ decreases.

An observation containing a large slot has sum at least $0.59-3(0.182)>0$, so its target is one. An observation containing no large slot has sum at most
$$
 \sum_{i=1}^4 l(v_i)\le 3l(0)+l(4)<1,
$$
using convexity on $[0,4]$ and $\sum v_i=4$. Its target is zero.

There are exactly $4\cdot52$ targets equal to one. Every large slot covers 52 of them and any pair covers at most one in common. At least four slots are needed, whereas five would cover at least $5\cdot52-10>4\cdot52$. Thus the indicator $z$ of the large slots has exactly four ones and $Az=f$. This is the pairwise intersection count from the [fixed-cover argument](../heraclitus_moore57_fixed_cover_fractional_far_completion_gap_20261211.md) applied **after** forcing a gap on signed real entries.

Now $y-z$ is constant on each part. The same norm identity as above gives $4=\|z\|^2=4+\sum_i(m_i-1)^2/56$, so $y=z$. This closes both versions of the theorem. The proof works with arbitrary matchings, including alternating or symmetric local groups.

## Boundaries

The second version still works when the five branches are not specified in advance. Equivalently any nonbinary projection satisfying the diagonal condition has a negative entry involving each complement of five branches. In the first version, use of *binary* on tested tables matters. For a partly tested row, separate nonnegative parts could have norm deficits paid for by negative entries elsewhere. The four-part argument uses exactly the five-branch cut to exclude repeated routes. Its inequality at five unknown parts with 51 clean branches no longer puts a gap around $1/2$ for all part norms. The next question is whether the shared columns of that six-branch cut force a stronger inequality.

For exact constants and an independent test of the numerical steps, run `python3 -B check_erasure.py` and compare [the output](check_erasure.out).
