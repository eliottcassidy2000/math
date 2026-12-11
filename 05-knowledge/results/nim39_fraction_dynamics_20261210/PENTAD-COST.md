# How many local moves does one losing pentad cost?

A losing circuit on five norm-circle labels has five occupied sites. Measuring it by the number of translates of a **single** local encoder word needed to build it gives a different metric. A Frobenius image obtained simply by squaring all five labels can be very far in this second metric. The incoming Paley-trade result suggested asking for a fixed-size target with an unbounded cost in its local generators. [Incoming trade distortion on tournaments](../hardy_paley_primitive_trade_unbounded_cube_distortion_20261211.md) · [Encoder and circuit definitions](PENTAD-AUTOMATA.md)

**PROVED.** Write $q=2^m$, $N=q+1$ and mark a generator $\zeta$ on the norm circle. Use as local move the binary coefficient word of its degree-$2m$ minimal polynomial $f$, translated anywhere on the $N$-cycle. For all sufficiently large even $m$, there exists a **five-site** losing word that takes at least $N/8-O(N^{3/4})$ local moves. The actual cost has a more precise description for every sparse target. At the first composite Fermat order, using the actual radius-33 five-site move instead, a specific five-site Frobenius image requires **exactly 1,107,351,429 moves**.

## A circular prefix sum gives the metric

For a nonempty losing word $y$, let $k$ be its Hamming weight. Walk clockwise round its $N$ sites and take the prefix syndrome
$$
                    b_i=\sum_{0\le j\le i} y_j\zeta^{-j}.
$$
The final sum is zero because $\zeta^{-1}$ is a Frobenius conjugate of $\zeta$. Let $M_y$ be the largest number of sites on which this walk has any one fixed value. A different cut of the clock just translates the names of the values. Write $d_f(y)$ for the least number of translated $f$ moves generating $y$. Then
$$
 \left|d_f(y)-{N-M_y\over2}\right|
       \le {kH+\sqrt{kN(N/H+2\sqrt q)}\over 2}
       \quad (1\le H\le N).
$$
In particular, choosing $H$ near $\sqrt q$ gives error $O(k\sqrt q+\sqrt{k}\,q^{3/4})$. For a minimal circuit, the $k$ constant prefix values on successive gaps are distinct. Thus $N-M_y$ is just the circular span, $N$ minus the largest gap.

**Proof.** Multiplication by $f$ solves the convolution equation $f*x=y$; the Hamming weight of a solution counts moves since two identical translates cancel. The causal impulse response $1/f$ has coefficients $\mathrm{Tr}(c\zeta^i)$ for $i\ge0$, for some fixed $c\ne0$, with absolute trace from $\mathbb F_{q^2}$. Indeed its first $2m$ bits specify a unique homogeneous trace recurrence and both sequences then satisfy that recurrence. All circular solutions are
$$
                 x_i=\mathrm{Tr}((a+c b_i)\zeta^i),
                     \qquad a\in\mathbb F_{q^2}.
$$
Superposition proves the formula across each impulse. Vanishing of the total syndrome glues the two ends of the clock. The $q^2$ choices of $a$ exhaust the kernel by the degree of $f$.

On a gap with $a+cb_i=0$, all bits vanish. On any other gap of length $L$, the sign sum of $(-1)^{x_i}$ has absolute value at most $H+\sqrt{L(N/H+2\sqrt q)}$. To see this, write $s_i=(-1)^{\mathrm{Tr}(u\zeta^i)}$ with $u\ne0$. For distinct shifts $h,h'$ the full-period correlation is a nontrivial norm-circle sum with parameter $u(\zeta^h+\zeta^{h'})$, bounded by $2\sqrt q$. The cyclic moving average $H^{-1}\sum_{h<H}s_{i+h}$ therefore has total squared norm at most $N/H+2\sqrt q$. Replacing a length-$L$ interval sum by its shifted average costs at most $H-1$, since the symmetric difference for shift $h$ has size at most $2h$. Apply Cauchy–Schwarz on that interval, then sum over gaps and use $\sum\sqrt L\le\sqrt{kN}$. Choosing the phase that cancels the most sites proves the two-sided estimate. [Norm-circle character bound](PETERSEN-WALK.md#nearly-orthogonal-binary-phases)

For the uniform five-site consequence, the square-field Zetterberg code has minimum distance five for even $m\ge4$. All five-site words are circuits. Take any nonzero separation in one such word. A power of two sends its circular distance into $[N/4,N/2]$: while the distance is below $N/4$, doubling doubles it. Frobenius transports the entire five-site word to another circuit. Its span is at least $N/4$. The lower bound follows. The local move $f$ always has radius $m$ after centering, while its number of taps may depend on the rung. [Five-site circuits and code-weight references](PETERSEN-CIRCLES.md)

## One five-site target at the first composite order

Use $N=4,294,967,297$ and
$$
 W=1+X^{26}+X^{33}+X^{40}+X^{66}
          = f(X)(1+X+X^2).
$$
Cyclic shifts account for the choice between centered and ordinary exponents. Let $s=2^{25}$. The target $W^s$ has five occupied sites at $s$ times the five displayed exponents. A particular preimage is $x=W^{s-1}$, of degree $66(s-1)<N$. The exact Hamming weight of this polynomial is **1,107,351,429**. For comparison, the corresponding weights at $s=2^{23},2^{24}$ are 276,827,681 and 553,673,141. Each of those smaller words is also the unique minimum preimage because twice its weight is below the minimum nonzero kernel weight $2,147,418,114$. The larger case needs a separate argument.

The causal impulse for $W$ is the sum of a nontrivial $f$-trace recurrence and a period-three sequence, by partial fractions into the coprime factors. The trace part is nonzero since $1/W$ has a pole at $f$. On consecutive gaps between the five impulses, the five trace phases of the particular preimage are distinct, because a collision would give a proper subrelation of the pentad. Its trace phase is zero on the gap after the last impulse: the particular polynomial is identically zero there, and an $f$-recurrence agreeing with a period-three sequence for at least $\deg W$ terms must agree everywhere and hence vanish. All other preimages add a nonzero $f$-trace recurrence, since the order-three factor is invertible on this ring. For such a preimage, at most one of the other four gaps can have zero trace phase, and each of those gaps has length at most $26s=872,415,232$.

On each remaining gap split the period-three signs into their three residue classes. The interval estimate applies in each class because $\zeta^3$ is still a generator. There are at most fifteen intervals, with total length at most $N$. Taking $H=2^{20}$, their total sign-sum error is less than $110,000,000$ by the preceding bound. Every other preimage consequently has weight at least $(N-872,415,232-110,000,000)/2$, which exceeds 1.65 billion. This proves strict optimality. It is an example of a short description of a distant configuration: one Frobenius operation versus more than a billion generator translates.

The exact weights use ordinary polynomial division over the binary field. Solve $W x=W^s$ consecutively in blocks of sixteen coefficients. Its four nonconstant feedback delays 26, 33, 40 and 66 exceed the block length, so each block reads only the preceding 128-bit buffer. The replay checks the predicted final degree, the zero tail and the three exact weights. Compile `pentad_cost.cpp` with `c++ -std=c++17 -O3 -o /tmp/pentad-cost pentad_cost.cpp` in this directory and run `/tmp/pentad-cost`.
