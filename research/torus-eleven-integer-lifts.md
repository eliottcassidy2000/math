# Which cycles have an integer realization of average one?

**PROVED.** Let $n\ge2$ and index a vector cyclically modulo $n$. Put
$$
 D_c(j)=\sum_i(c_i-c_{i-j})^2,\qquad R(j)=j(n-j)\quad(0\le j<n).
$$
The [three floor readings](torus-eleven-cycle.md#2-keep-the-pairs-in-the-three-floor-sums)
give this particular $R$ without choosing weights. We impose the additional
normalization $c_i\in\mathbb Z_{\ge0}$ and $\sum c_i=n$, one unit per
vertex on average. The problem is to realize **all** $D_c(j)=R(j)$ with
one vector. Here is the entire answer.

| $n$ | number of labelled solutions | rotation orbits |
|---|---:|---:|
| 5 | 10 | 2 |
| 7 | 14 | 2 |
| 11 | 11 | 1 |
| every other $n\ge2$ | 0 | 0 |

For 11 take
$$
 c=(0,1,0,1,2,3,2,1,0,1,0),\qquad c_i-c_{i-1}=\left(\frac{i}{11}\right).
$$
The zero difference marks the index 0. Moving it to $b$ gives $c_{i-b}$.
This is the reason eleven is singled out. The normalization matters.
Allowing the mass to vary gives solutions at **every odd prime**.
Section 2 specifies the admissible masses for each sign.

## 1. A short certificate at every odd prime

Write $p=2r+1$ prime, $y_i=c_i-c_{i-1}$, $\chi$ the quadratic character
extended by $\chi(0)=0$. For **arbitrary integer** $c$ the following
conditions are equivalent.

1. $D_c(j)=j(p-j)$ for every $0\le j<p$.
2. $\sum y_i^2=p-1$ and
   $\sum_i\binom{i}{k}c_i=0\bmod p$ for $0\le k\le r-2$.
   The list is empty at $p=3$.
3. $y_i=\varepsilon\chi(i-b)$ for one $b$ and one sign $\varepsilon$.

**Proof.** For the cycle Laplacian $\Delta v_j=2v_j-v_{j-1}-v_{j+1}$,
$$
 \Delta D_c(j)=-2\sum_i y_i y_{i-j},\qquad
 \Delta R(j)=2-2p[j=0].
$$
Both profiles vanish at zero and the only harmonic functions are constant.
Thus (1) is equivalent to autocorrelation $p[j=0]-1$. This holds for
$\chi$ since for $j\ne0$, $i/(i-j)$ on $i\ne j$ runs through the field
except 1, and $\chi(i)\chi(i-j)=\chi(i/(i-j))$ there. Hence (3) gives (1).

Work in $\mathbb F_p[X]/(X^p-1)=\mathbb F_p[X]/((X-1)^p)$.
For $Y=\sum y_iX^i$, autocorrelation gives
$$
 Y(X)Y(X^{-1})=-\sum_{i=0}^{p-1}X^i=-(X-1)^{p-1}.
$$
Inversion preserves the order at 1 and the product is nonzero, so $Y$
has order $r$. This applies to the character polynomial as well.
As $Y=(1-X)\sum c_i X^i$, expansion at 1 gives the moments in (2).
The energy is $D_c(1)$.

For the converse let $H_{ia}=\chi(i-a)$, so $H^T H=HH^T=pI-J$
with $J$ all ones. Under (2), $Y$ has order at least $r$.
The polynomial for $z=H^T y$ is the product of $Y$ with the inverted
character polynomial. It lies in the span of $(X-1)^{p-1}$ modulo $p$.
Thus **all entries of $z$ are congruent**. Write $z=a{\bf1}+pw$ for
an integer vector $w$. Since $\sum z_i=0$, $\sum y_i=0$ and
$\|z\|^2=p(p-1)$,
$$
 \sum_{i<j}(w_i-w_j)^2
 =\frac{p\|z\|^2-(\sum z_i)^2}{p^2}=p-1.
$$
If the minimum occurs $h$ times, the left side is at least
$h(p-h)\ge p-1$ since $w$ is nonconstant. Equality forces $h=1$ or
$p-1$ and unit gaps across the cut. It follows that
$z=\pm(pe_b-{\bf1})$. Applying $H$ gives $py=\pm pH e_b$, proving (3).
The unique zero distinguishes the translates and the remaining entries
distinguish the signs. $\square$

**FINITE-EXACT sharpness at eleven.** For mass 11 the zeroth moment is
automatic. Of $\binom{21}{10}=352716$ weak compositions, imposing
$D_c(1)=10$ leaves 4400. The moments $k=1,2,3$ successively leave
286, 99 and 11. The last one is essential in this order. Checking
$D_c(2),\ldots,D_c(5)$ directly after the energy test returns exactly
the same eleven labelled vectors. No assumption of binary differences
is made in this enumeration or the proof.

## 2. The mass and the sign

Put $s_i=\sum_{a=0}^i\chi(a)$ and define
$$
 m_+=\sum_i(s_i-\min s),\qquad m_-=\sum_i(\max s-s_i).
$$
For a prescribed total $m$, the sign $\pm$ gives exactly $p$ nonnegative
integer vectors if $m-m_\pm\in p\mathbb Z_{\ge0}$, and zero otherwise.
Indeed each primitive is unique up to adding an integer constant. The
two displayed masses use the shifts making the minimum entry zero.
Rotation commutes with differences. This proves the general prime rule.

To see why the average-one search stops, first $D_c(1)$ is even by
reduction modulo 2, excluding even $n$. Sum $D_c(j)$ over all $j$ to get
$$
 2n\sum_i c_i^2-2m^2=\frac{n(n^2-1)}6,\qquad
 \sum_i c_i c_{i+(n-1)/2}=\frac{m^2}{n}-\frac{n^2-1}{24}
$$
where the second identity subtracts half the maximum distance from
$\sum c_i^2$. At $m=n$, integrality of $\sum c_i^2=n+(n^2-1)/12$
excludes multiples of 3. Nonnegativity of the last inner product
gives $n^2-1\le24n$, hence $n\le24$. All remaining numbers are prime.

| $p$ | 5 | 7 | 11 | 13 | 17 | 19 | 23 |
|---|---:|---:|---:|---:|---:|---:|---:|
| $m_+$ | 5 | 7 | 11 | 26 | 34 | 38 | 69 |
| $m_-$ | 5 | 7 | 22 | 26 | 34 | 38 | 46 |

These finite sums of characters and the prime rule prove the table
at the start. For example the primitive for 11 already has minimum
zero and maximum 3. Its opposite needs $11\cdot3-11=22$ units.
Dropping nonnegativity would also allow $2{\bf1}-c$ at mass 11.

There is a direct reading in the
[triangular AM–GM convention](../05-knowledge/results/triangular_tiling_amgm_umbral_scc_20261204/README.md).
For nonnegative $c$, $D_c(j)$ is twice the sum of the AM minus GM
gaps of $c_i^2,c_{i-j}^2$. With $T_k=k(k+1)/2$, the mass equation gives
$\sum T_{c_i}=n+(n^2-1)/24$ at average one. For $n=11$ the sum of
squares is 21 and the triangular sum is 16. These totals alone lose
the cyclic order.

## 3. The exact cost of an integer Fourier coefficient

For $\zeta=e^{2\pi i/11}$ prescribe $v=\sum_{i=0}^9 d_i\zeta^i$ with
$d_i\in\mathbb Z$, and the mass $m$. There is a nonnegative integer
$b$ with $\sum b_i\zeta^i=v$ and $\sum b_i=m$ exactly when
$$
 h=\frac{m-\sum d_i}{11}\in\mathbb Z,\qquad
 h\ge-\min(0,d_0,\ldots,d_9).
$$
Indeed $b=(d_0,\ldots,d_9,0)+h{\bf1}$ by the cyclotomic relation.
Even the triangle bounds $|\sigma(v)|\le m$ in every embedding and
the right congruence miss the sign condition. At $v=-2,m=9$ one
entry is $-1$. The first feasible mass is 20.

Using all ten embeddings gives
$$
 \operatorname{Tr}(v\bar v)=11\sum b_i^2-m^2 .
$$
This follows by summing the roots of unity in each off-diagonal term.
If $m=11q+r$, $0\le r<11$, smoothing two entries differing by at
least two shows
$$
 \sum T_{b_i}\ \ge\ 11T_q+r(q+1)
 =\sum_{k=0}^{m-1}(1+\lfloor k/11\rfloor).
$$
Equality means exactly $r$ entries are $q+1$ and all others $q$.
Thus the minimum trace is precisely $r(11-r)$. Among these minimizers
for $1\le r\le10$, $D_b(1)=2$ picks one interval of extra units,
because this counts its two boundary changes. With $u=\sum c_i\zeta^i$
for the distinguished vector instead,
$$
 \operatorname{Tr}(|\zeta^a u-\zeta^b u|^2)=11R(a-b).
$$
Here the difference of the two rotated vectors has total zero.
This realizes the floor distances on the torus orbit in the trace metric.

## 4. Why 252 sign choices can reduce to one

Here is a second route conditional on a specified symmetry of the
differences. It explains the size of the ambiguity before that symmetry
is imposed. Let $Q=\{1,3,4,5,9\}$, $\alpha=\sum_{q\in Q}\zeta^q$ and
$\tau=1+2\alpha=\sum\chi(j)\zeta^j$. Since $-1$ is a nonsquare,
$\bar\tau=-\tau$ and the character autocorrelation gives
$|\tau|^2=11$. Thus $\alpha^2+\alpha+3=0$. The norm of $x+\alpha y$
is $x^2-xy+3y^2$, the [level-11 shell form](../05-knowledge/results/moore55_level11_signed_fibonacci_diagonals_20261201/README.md)
with one sign changed.

Over $\mathcal O=\mathbb Z[\alpha]$, take weights $w=x+\alpha y$
with integer vectors $x,y$. The conditions
$\sum_j w_j\zeta^{rj}=0$ for $r\in\{0\}\cup Q$ are equivalent to
$$
 \sum y_i=0,\qquad x=(y-Hy)/2.
$$
Indeed $H$ has Fourier multiplier $\tau$ on $Q$, and modulo 2
$H=J-I$, so the formula gives integers and all the desired zeros.
Conversely the zero mode forces both sums zero. Subtraction of the
given construction then leaves a rational vector vanishing at
$\zeta$ and of sum zero, hence zero. Using $H^T=-H$ gives
$$
 \sum_j N(w_j)=\frac{\|Hy\|^2+11\|y\|^2}{4}
              =\frac{11}{2}\sum_j y_j^2.
$$
The minimum nonzero solutions, up to sign, are indexed by the 55
unordered pairs via $y=e_i-e_j$. At $y=H e_b$ the weight is 5 at
$b$, $\alpha$ on $b+Q$ and $\bar\alpha$ on the remaining vertices,
with total norm 55.

Reduction modulo 2 gives $\mathcal O/(2)=\mathbb F_4$. In a residue
field containing the reduced $\zeta$ the six Fourier equations are
exactly the kernel conditions for the map $w\mapsto\sum w_j f(\zeta^j t)$
in characteristic two, by the [odd coefficients](torus-eleven-cycle.md#4-what-the-newform-sees).
The reduction of the integer construction depends only on the even
mask $y\bmod 2$. In fact changing $y$ by $2v$ of sum zero changes $x$
by $v-Hv$, even. All $2^{10}$ masks lift and the coefficient of
$\alpha$ distinguishes them. This fills the kernel since the six
Fourier rows are independent over the splitting field, so its
dimension over $\mathbb F_4$ is at most five.

There are eleven even masks of maximum weight ten. For the one
missing index 0, minimum squared norm forces $y_0=0$ and five $+1$
and five $-1$ elsewhere. Of the $\binom{10}{5}=252$ possibilities,
$32,160,60$ have respectively $0,1,2$ antipodal pairs both positive.
For $d$ such pairs choose $d$ double positives, $d$ double negatives
and one sign in each remaining pair, giving
$\binom5d\binom{5-d}d 2^{5-2d}$. The 32 with $d=0$ are odd functions.

For those 32, write $\varepsilon_j=y_j=-y_{11-j}$ for $1\le j\le5$.
If $y_i=c_i-c_{i-1}$ and $\sum c_i=11$, summation by parts gives
$$
 0\equiv-\sum_i i y_i\equiv-2\sum_{j=1}^5 j\varepsilon_j\pmod {11}.
$$
The signed sum is odd with absolute value at most $T_5=15$. It must
be $\pm11$. To get $11$ from 15 change only the sign at 2. The
opposite choice gives $-11$. These are exactly $\chi$ and $-\chi$.
The nonnegative mass test removes the second. Without the oddness
assumption the sign argument alone fails, for example positives
$\{1,2,3,7,9\}$ give a primitive of minimum mass 11. Section 1
derives the needed symmetry from the full distances without assuming it.

The [checker](../04-computation/experiments/torus_eleven_cycle.py)
and [output](../04-computation/experiments/torus_eleven_cycle.txt)
cover both notes. The 252 here counts lifts of a specified mask.
Transferring such a count to a survival inequality for tournament words
would require a weight-preserving map. That step remains **OPEN**.
