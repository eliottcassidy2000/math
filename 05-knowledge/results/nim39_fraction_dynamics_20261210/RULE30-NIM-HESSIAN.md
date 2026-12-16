# Four center reads on a Nim plane and the first two Rule 30 problems

**PROVED reduction.** A local test on the binary digits of time suffices for both nonperiodicity and limiting balance. It needs only four center reads per trial. The four times have Nim sum zero. Under the same test with separated groups of digits, the mean time of a one-tape algorithm must grow faster than the input length in **digits**. The required cancellation for the actual seed is **OPEN**, as is the much larger running-time bound of [Problem 3](https://rule30prize.org/).

**FINITE-EXACT.** On the first $2^{23}$ dates the signed test with interleaved digits gives
$$
             \frac{277664}{30450647040}=0.00000911849\ldots .
$$
A separate integer certificate on this same prefix gives **at least 4,036,064 wrong answers** for every predictor that XORs an arbitrary function of the odd-position digits with an arbitrary function of the even-position digits. It also bounds correlation with every real frequency by $0.03773$. No extrapolation in the number of digits is used for these statements.

## The test

Let $c(t)$ be any binary sequence, $s(t)=(-1)^{c(t)}$. At width $k$ choose any two disjoint groups $I,J$ of binary digit positions in $[0,k)$, with sizes $a,b\ge2$. Unused positions are allowed. Choose $t$ uniformly below $2^k$, a uniformly random unordered pair of different positions in $I$, and independently a pair in $J$. Let $u,v$ be the two masks of weight two so obtained. Define
$$
 R_k=\mathbb E_{t,u,v}\ s(t)s(t\oplus u)s(t\oplus v)s(t\oplus u\oplus v).
$$
This is $1-2\Pr(\text{odd output XOR})$. The four indices are distinct. It is useful to keep the row and column groups separately visible, as in [the five-query identity](RULE30-NIM-QUERIES.md).

**Theorem.** Suppose $a,b\to\infty$. If $\liminf R_k\le0$, the sequence cannot be eventually periodic. If $\limsup R_k\le0$, then
$$
       \sup_{\theta\in\mathbb R}
       \left|\frac1N\sum_{t<N}s(t)e^{2\pi i t\theta}\right|\longrightarrow0.       \tag{1}
$$
In particular both colors have frequency $1/2$, even on each fixed arithmetic progression. The groups can be chosen afresh at every width. They can grow arbitrarily slowly.

## The small matrix behind the test

Write $e_i=2^i$ and abbreviate $t_i=t\oplus e_i$, $t_{ij}=t\oplus e_i\oplus e_j$. At **one** base time form the $a\times b$ sign matrix
$$
 H_t(i,j)=s(t)s(t_i)s(t_j)s(t_{ij}).
$$
These are the signs of the mixed Boolean second differences of $c$. They have exactly the singular values of the corner matrix $(s(t_{ij}))$ by row and column sign changes. Define
$$
 \eta_k=\mathbb E_t\frac{\|H_t H_t^\top\|_F^2}{a^2b^2}
 = 1-(1-1/a)(1-1/b)(1-R_k).                                      \tag{2}
$$
Indeed expand the squared Frobenius norm as a rectangle with two independent row choices and two independent column choices, allowing repeats. A repeated row or column earns $+1$. Otherwise all signs other than the four corner terms cancel. Moving the origin to the first corner gives the uniform origin of the test. This proves (2), including the diagonal correction, and shows $\liminf R_k\ge0$ when both groups grow.

For periodicity alone there is an even cheaper obstruction. If $c$ has period $p$ after time $T$, **every** $H_t$ has real rank at most $p+T$. Extend the periodic tail to time zero. For this extension a row is determined by the residue of $t_i$ modulo $p$, since $t_{ij}=t_i+(1-2\,\mathrm{bit}_j(t))2^j$. The $ab$ corner addresses are distinct, so at most $T$ entries change. By Cauchy on the squared singular values, $\eta_k\ge1/(p+T)$. Even one matrix of unbounded rank along a series of widths would suffice for Problem 1.

## From two-bit displacements to unrestricted rectangles

Partition all $k$ digits into two parts $A,B$ with $I\subseteq A$, $J\subseteq B$. Form the full sign matrix $X(x,y)=s(x+y)$ with $x$ supported in $A$, $y$ in $B$. Set $M=2^k$. For **every** such cut
$$
 P(X):=\frac{\|XX^\top\|_F^2}{M^2}\ \le\ \eta_k.                   \tag{3}
$$
To see the inequality, let $g$ be any real function of the row bits. Averaging the product $g(x\oplus e_i)g(x\oplus e_{i'})$ over a uniform $x$ and independent uniform $i,i'\in I$ gives
$$
  \mathbb E_x\left(\mathbb E_i g(x\oplus e_i)\right)^2\ \ge\
          (\mathbb E_x g(x))^2 .
$$
Use this with $g$ the product of two entries in a row at the two chosen columns. This replaces the row choices in (2) by independent unrestricted rows, giving a lower bound. Do the same for columns at these two rows. The final expectation is exactly $P(X)$. In particular digit positions outside both groups cause no loss. This step uses the square of a one-digit average. A single displacement can have negative correlation.

If a complex-valued matrix $Y$ on that cut has rank $\le r$ and entries bounded in modulus by one, then
$$
 \frac{|\langle X,Y\rangle|}{M}\le (r P(X))^{1/4}
                          \sqrt{\frac{|\operatorname{supp}Y|}{M}}.           \tag{4}
$$
Project $X$ onto the column space of $Y$ by $\Pi$. Then $\|\Pi X\|_F^2=\langle\Pi,XX^\top\rangle\le\sqrt r\, M\sqrt{P(X)}$. Apply Cauchy with $Y$.

Every frequency in (1) is a rank-one test, since $t=x+y$. Restricting to a dyadic interval aligned at its own length fixes leading digits, preserving rank one. For $M/2<N\le M$, split $[0,N)$ into aligned intervals with at most one of each length. The sum of the square roots of their lengths is $\le\sqrt M/(1-2^{-1/2})$. Hence (1) follows from (2)–(4) uniformly over incomplete prefixes. Filtering by a residue class is a finite sum of such frequencies. This finishes the theorem.

## What is measured physically?

Take the single live seed, the notation of [THM-4210, block currents](../../../01-canon/theorems/THM-4210-rule30-lossless-dyadic-block-current-cartier-tree.md), and binary Laurent polynomials
$$
 A_t=\sum_x a_t(x)z^x,\quad Q=z^{-1}+1+z,\quad
 N_t=\sum_x a_t(x)a_t(x+1)z^x,\quad
 U_h(t)=\sum_{l=0}^{h-1}Q^{h-1-l}N_{t+l}.
$$
Then $A_{t+h}=Q^hA_t+U_h(t)$. For $i\in I,j\in J$ put $h=2^i,l=2^j$, and let $v$ be $t$ with those two bits cleared. The bit whose sign is $H_t(i,j)$ equals
$$
 [z^0]\left((z^h+z^{-h})(z^l+z^{-l})A_v+
 (z^l+z^{-l})U_h(v)+U_l(v+h)+U_l(v)\right).                  \tag{5}
$$
Indeed the four rows are at $v,v+h,v+l,v+h+l$. Add them using the current identity, then use $1+Q^{2^i}=z^h+z^{-h}$. There are just four off-center row reads, two off-center current reads and a difference of two scalar currents. For the linear rule with $N_t=0$ and the same seed, the four spatial terms cancel by reflection. The resulting all-ones matrix fails the test. Treating the nonlinear collisions as arbitrary independent noise would erase exactly the dependence to be proved.

The coefficient identity (5) is verified as `Rule30Nim.plane` in [Lean](Rule30NimCurrent.lean). See [the dyadic table](RULE30-NIM-TABLE.md) for the build and axiom reports.

Thus one physical target is to show that for a typical $k$-bit age the matrix from (5) has **no singular value comparable to $\sqrt{ab}$**. More precisely this means $\|H_t\|_{\rm op}/\sqrt{ab}\to0$ in probability. It is equivalent to $\eta_k\to0$ since the normalized fourth moment lies between the fourth and second powers of this ratio and the ratio lies in $[0,1]$. This is stronger than just counting the number of nonzero entries in the binary derivative matrix. It suffices to find two growing sets of scales where the cancellation holds.

## Relevance to the time question

Choose $I$ in the lowest third and $J$ in the highest third, and suppose $\eta_k\to0$. On the [kit's one-tape model](RULE30-NIM-QUERIES.md) every exact machine then takes $\omega(k)$ steps on average on the $k$-digit inputs. If $\eta_k=O(k^{-\delta})$ for a fixed $\delta>0$, the bound is $\Omega(k\log k)$.

Indeed (3) holds at every intervening tape cut. As in [the crossing argument](../../../research/rule30-crossing-moments.md), inputs with the same complete transcript of states crossing that cut form a rectangle, and the answer there depends on just the halting side. The input restriction to exactly $k$ digits fixes the leading bit and hence is itself rectangular. With $q$ machine states and at most $h$ crossings there are at most $r=(q+1)^{h+1}$ transcripts. The answer matrix on this union, extended by zero, has rank at most $r$. If the union occupies a fraction $\beta$ of the full cube, (4) gives $\beta\le\sqrt{r\eta_k}$. Taking $h=\lfloor\frac12\log_{q+1}(1/\eta_k)\rfloor$ makes that fraction tend to zero. Sum expected crossings over the middle third. This uses one local statistic to treat many cuts simultaneously. It falls well short of time linear in the **value** of the input.

### Limits of the criterion

* Using just **one** flipped digit per group fails. With the interleaved groups, let $c(t)$ be the binary product of the parity of all even-position digits and the parity of the digits at positions $1\bmod4$. The one-flip rectangle is negative exactly when the odd-position choice is $1\bmod4$. Its bias tends to zero although only a quarter of the outputs are ones on full cubes.
* Even optimal-order local cancellation allows easy computation. Let $c(t)$ instead be the XOR over all $i<j$ of $\mathrm{bit}_i(t)\,\mathrm{bit}_j(t)\langle i,j\rangle_2$, where the last factor is the binary inner product of the **indices**. Now $H_t(i,j)=(-1)^{\langle i,j\rangle_2}$ on disjoint groups. This is a submatrix of a Walsh matrix of order $K=2^{\lceil\log_2 k\rceil}$, so $\eta_k\le K/(ab)=O(1/k)$ for groups of linear size. A polynomial number of scans in $k$ suffices to evaluate the function. Even a successful proof of this test would need more for Problem 3.
* Conversely, the parity of all time digits is balanced by pairing adjacent dates, while every such rectangle has sign $+1$. The test demands more than balance.

## Exact prefix results

Use odd-position versus even-position digits (positions start at zero) or the first and last $\lfloor k/3\rfloor$ digits. Counts include every base time, with **unordered distinct** pairs in each group. Each unmarked rectangle is counted at its four origins.

| $k$ | Groups | Negative tests | Tests | Signed excess |
|---:|---|---:|---:|---:|
| 21 | interleaved | 2,595,281,632 | 5,190,451,200 | −112,064 |
| 22 | interleaved | 6,344,098,932 | 12,687,769,600 | −428,264 |
| 23 | interleaved | 15,225,184,688 | 30,450,647,040 | 277,664 |
| 23 | ends | 1,849,603,628 | 3,699,376,128 | 168,872 |

At $k=23$ the interleaved $\eta_k$ still equals $24361628288/146163105792$, about $0.16667$, because of the repeated-index terms in (2). The much smaller signed excess alone cannot replace it in (3).

For the full $2048\times4096$ interleaved sign matrix the [checker](rule30_nim_hessian.py) obtains $\|XX^\top\|_F^2=51\,508\,064\,056$ and certifies $\|X\|_{\rm op}^2<11940$. Write $G=XX^\top$. A rounded Cholesky factor $C$ is used **only as a candidate**. Integer arithmetic verifies that $2^{36}(11940\,\mathrm{Id}-G)-CC^\top$ has positive diagonal strictly larger than the sum of absolute off-diagonal entries in each row. Hence it is positive definite. The candidate entries are bounded by $2^{25}$, so length-2048 dot products fit in signed 64 bits. The residual entries are checked below $2^{49}$ in absolute value before summing.

A separated unit-modulus predictor therefore has absolute correlation less than $\sqrt{11940/2^{23}}$. For a separated sign predictor this gives the claimed error count by taking half of $2^{23}$ minus half the maximum signed sum. Row and column sign changes leave the certificate bound unchanged, the same invariance used separately on each board in [the five-query formula](RULE30-NIM-QUERIES.md).

### Reproduction

From the repository root, using Python 3.10+ and NumPy, reuse the [center generator](../../../04-computation/experiments/eight_rule30.cpp) or its byte file. The script checks the SHA-256 from the [eight-way prefix computation](../../../research/rule30-eight-center.md), evaluates the two local tests at widths 6 through 23, checks (2) by direct small matrices through width 10 and certifies the large Gram bound.

```sh
d=$(mktemp -d)
c++ -O3 -std=c++17 -march=native 04-computation/experiments/eight_rule30.cpp -o "$d/center"
"$d/center" 8388608 "$d/bits"
python3 -B 05-knowledge/results/nim39_fraction_dynamics_20261210/rule30_nim_hessian.py "$d/bits"
```
