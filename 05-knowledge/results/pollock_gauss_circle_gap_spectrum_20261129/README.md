# Gauss circle counts for fixed-moment Pollock moves

November 29, 2026. Follow-up to the [two-guard 49 selector](../pollock_49_square_phase_two_guard_20261129/README.md), [Pell square labels](../pollock_pell_square_letters_20261128/README.md), and [square-sum window 25–32](../erdos_11_23_51_square_sum_25_32_20261129/README.md). The exact transfer concerns a particular Walsh family of five-tetrahedral moves, not all Pollock representations.

## 1. A circle counts the moves, and the moves recover the circle discrepancy

For positive odd \(u\le v\), guard \(g=\pm1\), and \(w=\pm1\), take the four indices
\[
t+\tfrac12(-g+\varepsilon_1u+\varepsilon_2v+\varepsilon_3 w),
\quad \varepsilon_1\varepsilon_2\varepsilon_3=1,
\]
and the fifth index \(t+2g\). Choose \(t\) large enough that all indices are at least 2. Write \(F(x)=(x^3-x)/6\). The same character sum as in the 49-selector proof gives equal first moments \(5t\) and second moments \(5t^2+5g^2+u^2+v^2+1\). Switching \(w\) increases the sum of the five \(F\) values by exactly \(h=uv\). The normalized second moment is \(s=u^2+v^2\).

For fixed \(s\) the gap identifies the unordered pair: \((u+v)^2=s+2h\) and \((v-u)^2=s-2h\). Thus one circle shell counts **distinct gaps within that shell**. Across shells, the same gap can recur. Count a pair \(\{u,v\}\) just once, not once per guard or translate.

Let \(C(X)=\#\{1\le u\le v: u,v\text{ odd},\ u^2+v^2\le X\}\), \(D(X)=\#\{u\ge1:u\text{ odd},\ 2u^2\le X\}\), and \(N(X)=\#\{(x,y)\in\mathbb Z^2:x^2+y^2\le X\}\). Then
\[
\boxed{8C(X)-4D(X)=N(X/2)-N(X/4).}
\]
Indeed, even-norm lattice points are exactly the image of \((x,y)\mapsto(x+y,x-y)\), with norm multiplied by 2. Remove the both-even points, counted by dilation by 2. The remaining odd-odd points have eight sign/permutation images, except diagonal points, which have four. In particular \(C(X)\sim\pi X/32\). Writing \(E(X)=N(X)-\pi X\) gives the exact centered relation
\[
C(X)-D(X)/2-\pi X/32=\frac{E(X/2)-E(X/4)}8.
\]
Conversely, summing \(8C(2X/2^j)-4D(2X/2^j)\) over \(j\ge0\) telescopes to \(N(X)-1\). For any \(\theta>0\), an \(O(X^\theta)\) error bound for the diagonal-corrected Pollock card census is therefore **equivalent**, at the same exponent, to the corresponding Gauss circle estimate in squared-radius units. This is a transfer of the circle problem, not an improvement to its error term; see [Lester–Wigman](https://doi.org/10.1112/jlms.12977) for circle-error context.

## 2. Why 25 makes an extra move, but 9 and 49 do not

The square gap \(p^2\) is the diagonal pair \((p,p)\). Its companion gaps in the same moment shell depend on the Gaussian factorization of \(p\). For a prime \(p\equiv3\bmod4\), \(p\mid u^2+v^2=2p^2\) forces \(p\mid u,v\). Hence this shell has only the diagonal pair. For \(p\equiv1\bmod4\), write \(p=a^2+b^2\), \(a>b>0\). The pair \((a-b,a+b)\) is odd and also lies on the same shell. Unique factorization in \(\mathbb Z[i]\) shows there are exactly these two positive unordered pairs: a Gaussian integer of norm \(2p^2\) has one factor \(1+i\), and the two norm-\(p\) factors can be allocated as one of each conjugate (diagonal) or both the same (the off-diagonal pair, with the alternative its conjugate).

| Square-sum label | Shell \(s=2p^2\) | Odd positive pairs | Gaps |
|---:|---:|---|---|
| 9 | 18 | \((3,3)\) | 9 |
| 25 | 50 | \((1,7),(5,5)\) | 7, 25 |
| 49 | 98 | \((7,7)\) | 49 |

Both pairs at shell 50 share the same center height for fixed \(t,g\): the lower and upper heights are that center plus or minus \(uv/2\). Thus the four successive levels relative to their lowest are \(0,(25-7)/2,(25+7)/2,25=0,9,16,25\). Equivalently \((3+4i)(1+i)=-1+7i\) on the doubled circle. This recovers the first Pell card via an ordinary circle shell. The split/inert distinction here is not the doubling-order distinction mod \(p^2\) from Erdős 11; for example both 3 and 7 are inert, but the doubling orders at 9 and 49 have opposite parity.

## 3. Exact inverse for a gap and a sharp height penalty

Fix a positive odd gap \(h\). The moment-minimal pair is \(u\) the largest divisor of \(h\) at most \(\sqrt h\), \(v=h/u\): \(u^2+v^2\) increases as the factors become more unequal. This same pair also minimizes the **actual lower height** within the two-guard family with positive summands, among all centers and both guards.

For the proof, put \(A=(u+v)/2\). If \(h>1\), the smallest legal centers are \(t=A+2\) at \(g=-1\), and \(t=A+3\) at \(g=1\), since the smallest of the four offsets over both lists is \((-g-u-v-1)/2\). The fifth index also satisfies the bound there. The lower list for \(g=-1\) is
\[
(2A+2,\ u+3,\ v+3,\ 2,\ A).
\]
For \(g=1\) it is the same first four indices with the fifth changed to \(A+5\), so \(-1\) wins. Increasing \(t\) only increases all summands. At fixed product, moving away from the closest factor pair raises both \(u+v\) and the larger factor \(v\); by convexity and monotonicity of \(F\) on positive indices this raises \(F(u+3)+F(v+3)\) (first hold the smaller total fixed, then add the extra total). It raises the other nonconstant summands as well. The gap-1 exception, checked directly, has minimum 65.

A prime gap \(p\) therefore has minimum lower height \((17/48)p^3+O(p^2)\) in this family. A square gap \(r^2\) has minimum \((11/6)r^3+O(r^2)\). The same inverse architecture has cubic cost in a prime gap, but only \(3/2\)-power cost in a square gap. Neither bound is asserted for other Pollock moves.

Finally \(C(X)\) is linear in \(X\), but the number of distinct gaps in the disk is sublinear: all are products in the ordinary \(\lfloor\sqrt X\rfloor\)-square multiplication table, which has \(o(X)\) distinct entries by [Ford](https://arxiv.org/abs/math/0607473). Thus even perfect circle counting would not supply a uniform absolute-gap selector at a linear moment budget. The factorization profile matters. For example \(X=10^6\) gives 98,359 cards but only 68,046 distinct gaps in the odd-positive disk.

Run **node replay.js** for both circle identities through squared radius 2000, the three special shells, the height minimizers for odd gaps through 1001, and the sample disk counts.
