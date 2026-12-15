# The last entirely positive row gives the exact apex

**PROVED.** Take positive integer input $g$, $A(t,x)=(D^t g)_x$ with $Dv_i=|v_i-v_{i+1}|$. Fix one target $(t,x)$ with $t>0$. For each $0\le r<t$ use the whole supporting word
$$
                v=(A(r,x),\ldots,A(r,x+t-r)),\qquad d=t-r.
$$
Call a word positive if **every** entry is positive. For a positive word put $q=\gcd_{1\le j\le d}|v_j-v_0|$ and when $q>0$ read
$$
             \omega=\bigoplus_{j\subseteq d}
                  \left(\frac{v_j-v_0}{q}\bmod 2\right).
$$
The subset relation is on binary places. Then
$$
 A(t,x)=q(\text{last positive word before }t)
       =\max_{\substack{r<t,\ v\text{ positive}\\q>0,\ \omega=1}}q.       \tag{1}
$$
Here $\gcd(0,\ldots,0)=0$, and an empty maximum is zero.

The first identity uses the [sibling gcd identity](../../../research/gilbreath_forced_gcd_tolls_and_low_prime_origins_20261214.md) at a zero anywhere on the row. Whenever a word contains a zero, the gcd of its differences equals the gcd of the word. All intervening words **after** the last positive one and before the target contain a zero. The gcd of the immediate differences therefore reaches the apex unchanged. A last positive word exists since the top is positive.

For any positive word of positive difference gcd $q$, the next row is divisible by $q$, and the apex divided by $q$ has parity $\omega$. To see this, translate the word by $-v_0$, divide by $q$ and take ordinary Pascal parity. Consequently every retained $q$ gives a positive odd multiple at the target. The last positive word attains equality whenever the target is nonzero. The simple counterexamples $(1,4,1)$ and $(1,2,6)$ show respectively why an earlier positive gcd needs the parity filter, and why a positive read can underestimate the target by an odd factor.

Two exact consequences go beyond a test on one plateau.

* For a **fixed target**, all positive $q$ in the maximum in (1) form a divisibility chain with the same 2-adic valuation. Distinct terms grow by factors at least three, since successive row gcds divide one another and all those quotients into the final height are odd.
* The last positive row can be selected from just the **zero locations** in the cone. Its difference gcd alone then suffices. Computing the zero locations themselves at arbitrary depth is a serious remaining problem. The maximum formulation removes the need to prove lastness.

## An exact test for the first bad endpoint

Write $p_0=3,p_1=5,\ldots$ for the consecutive odd primes and $g_i=(p_{i+1}-p_i)/2$. On any tape with $g_0=1$ forecast $b_j=\bigoplus_{i\subseteq j}(g_i\bmod2)$. For $n>0$ put $s=\max\{j<n:b_j=1\}$ and $u=n-s$. The [last-one test](GILBREATH-FIRST-FAILURE.md) gives $A(n,0)=|1-A(s,u)|$ under safety at all earlier endpoints. Thus if $s>0$ a **first failure at $n$**, under that same hypothesis, is equivalent to the existence of a positive word
$$
 (A(r,u),\ldots,A(r,n-r)),\quad 0\le r<s,\quad q\ge3,\quad\omega=1.          \tag{2}
$$
If $s=0$ simply test $g_n\ge3$. When $b_n=0$, the height $A(s,u)$ is odd, so **any** common divisor at least three of a supporting word's differences suffices, even without the positivity test. When $b_n=1$ an eligible $q$ in (2) is even and at least four.

There is one additional marker outside an exact terminal witness. On the **last** positive word let $c=v_0\bmod q$. Then
$$
                          A(r,u-1)\equiv c\pm1\pmod q.                \tag{3}
$$
Indeed $A(s,u-1)=1$ by the last-one identity. After the first difference on this neighboring cone, all sites except possibly its leftmost are zero modulo $q$. The residue of the exception is transported up to sign. This also applies to earlier positive witnesses. A witness selected deeper inside the cone by the record argument below need not inherit this adjacent marker.

## A record chooses a long word even if the last one is short

A drawback of (2) is that the last positive word can have length two. The following result selects a different target **inside the same cone** and gives a long interval without presuming caps on intervening rows. It uses the [positive-interval reduction](GILBREATH-CASCADE.md) and a time weight in place of adding separate bounds across height bands.

On a downward-closed collection of cells (here meaning closed under taking parents), take any positive nondecreasing height weight $f$ on $[b,G]$ with $b\ge2$ and $G$ the top maximum. For every positive word with $q\ge b$, $\omega=1$, and target in the collection, write $M=\max v$, and retain it only when
$$
                         r f(M)<(r+d)f(q).
$$
Then exactly
$$
 \max_{A(t,x)\ge b} t f(A(t,x))
     =\max_{\text{retained words}} (r+d) f(q).                        \tag{4}
$$
As before empty maxima are zero. Each right-hand candidate is bounded by the left side by (1) and monotonicity. Conversely choose the earliest positive-time maximizer on the left when its value is positive. Its last positive word has $q=A(t,x)$ by (1) and $M\ge q+1$ by positivity and nonconstancy. The cell attaining $M$ is in the collection. Earliest attainment gives precisely the strict retention inequality. In fact every earlier cell in the cone at height at least $b$ lies strictly below the same weighted score. The time factor vanishes at row zero.

### Concrete prime consequence

For a hypothetical first failure let $N=n+1$ and work just in the cone of $(s,u)$ from (2), so its top runs from gap $u$ to gap $n$. Use $b=3$ and $f(h)=\log(Gh)$ for $G$ the maximum over the first $N$ gaps. A first failure gives $G\ge3$. For $s>0$, one retained word at row $r$, position $x$, target time $t=r+d$ and difference gcd $q$ satisfies **all** of
$$
 \begin{gathered}
 x\ge u,\quad x+t\le n,\quad v_i>0,\quad q\ge3,\quad\omega=1,\quad
 t\log(Gq)\ge s\log(3G),\\
 t\ge s/2,\qquad
 d> t\frac{\log(M/q)}{\log(GM)}
      \ \ge\ \frac{s\log(M/q)}{4\log G}.                              \tag{5}
 \end{gathered}
$$
Moreover $A(t,x)=q$ and the word can be taken last positive. In particular:

* With $M\ge2q$, the interval has length at least $s\log2/(4\log G)$.
* With $M<2q$, it must have exactly two levels $m,m+q$ for $1\le m<q$, and $d>sm/(8q\log G)$.

This uses $\log(1+z)\ge z/2$ for $0\le z\le1$. The location, permitted width and height of the obstruction are coupled. The test has no global row cap and requires no hypothesized bound on a long all-zero strip.

**PROVED with the cited prime estimates.** For arbitrarily late failures, [the forecast period exclusion](GILBREATH-FIRST-FAILURE.md) gives $s=N^{1-o(1)}$. The [prime maximum-gap input](GILBREATH-MAXIMUM-CUTS.md) gives $G\le N^{21/40+o(1)}$. Thus the many-level alternative needs $d\ge N^{1-o(1)}$, while even the two-level one needs
$$
                    d\ge N^{19/40-o(1)},\qquad qd/m\ge N^{1-o(1)} .
$$
At every possible starting depth $r\le1.01\log_2\log N-1$, we have $d=t-r\ge N^{1-o(1)}$ in either case. The [adjacent-split theorem](GILBREATH-SPLIT-ENTROPY.md) then forces **all** of the following restrictions on such an early witness, with $L=\log N$.

1. It uses more than $\lfloor(\log_2 L-1)^2\rfloor$ distinct heights.
2. Its $q$ is less than $(2L)^{1-1/100000}$ and odd.
3. It must start later than $c\log\log N-1$ for some absolute $c>0$.

Indeed, for the first two arithmetic size tests put $p$ equal to the last prime supporting the interval, $X=p/2$, and use a physical window of length $X^{17/30+\epsilon}$ ending there. It fits because $p\ll N\log N$ and the support spans at least $2d$. We have $\log X\sim\log N$. Every depth-$r$ reading in this test is part of $v$. For oddness use [both parities](GILBREATH-DEEP-MARKERS.md) on the original support. For the last item apply [primitive cuts](GILBREATH-ARITHMETIC-TURNS.md) at depth $r+1$. These applications inherit the analytic hypotheses and cited preprint of the linked results. In particular a two-level witness in (5) has to start *beyond* the whole range (1) of the split theorem, up to the one-step slack.

**OPEN.** Excluding (5) inside those forecast cones suffices for Gilbreath together with the finite initial range. It is a sufficient condition only, because other peaks in a safe cone can produce a large record. Equation (2) remains the equivalence under prior safety.

## Two geometric conjectures and the four contacts

For cells of height $h=A(t,x)\ge2$ consider
$$
             x\ge 3t+h-2, \qquad\qquad ht<x+t.                        \tag{6}
$$
The first would strengthen the proposed staircase, with an extra column per additional height unit. The second is a different sufficient condition for the wall. It allows height two closer to the wall and constrains large heights more strongly. The two inequalities are **OPEN** on the infinite prime tape.

Both have exact positive-word tests. In (6) replace $h$ by every $q\ge2$ with $\omega=1$ from (1) and $t$ by $r+d$. Include the top row separately. Moreover, when searching for the first time of a violation one can discard any candidate that already has a violating parent-cone cell. For example a first violation of $ht<x+t$ requires
$$
              r(v_j-1)<x+j\ \text{at every }v_j\ge2,\qquad
              (q-1)(r+d)\ge x.
$$
At an index of maximum $M$ this implies $r(M-q)<qd$. These tests retain the spatial coordinate missing from (4).

**FINITE-EXACT.** On the first $2^{24}$ actual half-gaps, ending at prime 310,248,343, the first inequality has exactly these contacts:

| Column $x$ | Depth $t$ | Half-height $h$ | $x-3t$ |
|---:|---:|---:|---:|
|21|7|2|0|
|22|7|3|1|
|23|7|4|2|
|24|8|2|0|

The maximum of $ht/(x+t)$ among the same hot cells is **$14/15$**, attained only at $(23,7)$. Thus the coefficient of $h-2$ in the first inequality cannot be increased. The four cells also give the [four-sheet overlap obstruction](../../../research/gilbreath_four_sharp_sheets_two_unit_sheets_20261213.md). Here their heights select one common plane in $(t,x,h)$.

Run `python3 -B gilbreath_positive_records.py` with NumPy here. The [checker](gilbreath_positive_records.py) tests (1) and (4) with $f(h)=h$, time squared, equivalently by squaring (4) with $f(h)=\sqrt h$, on 417,488 cells of all positive words of lengths 2 through 7 over $1,\ldots,4$. On the primes the initial cap is 124 and row 238 is the first binary row. The scan tests only columns through $2G(t+1)$, beyond which the inequalities are strict and the ratio is below $1/2$ by the cap. The smaller [one-marker certificate](GILBREATH-FIRST-FAILURE.md) can stop at row 229 if only the wall matters.
