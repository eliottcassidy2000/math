# The missing condition is stronger than integer spectral multiplicities

**PROVED obstruction for a comparison model.** This changes the dual coefficients. It is **not** a counterexample for the disk, whose physical counts and spectral coefficients are tied to the very same $r_2$.

Use $A(x)=\#\{(a,b)\in\mathbb Z^2:a^2+b^2\le x\}$ and its adjacent-shell tests from [the turn bound](TURN.md). There exists **one fixed sequence** of nonnegative integers $r'(m)=r_2(m)+d_m$, $m\ge1$, with the following properties.

* It has precisely the same support as $r_2$, agrees modulo 8, and $r_2/3\le r'\le5r_2/3$. Its summatory change is $O(x^{1/4-1/200})$ through $x$. It has the [local gap law](FOURIER.md) with the same error for every fixed $q\ge73$.
* A real observable $\widetilde A$ has the same truncated circle expansion as $A$ with $r'$ substituted for $r_2$, to the usual error for cutoffs up to $\sqrt x$. For larger cutoffs we allow one additional unit of normalized error. It satisfies both the sixth and the $2\pi$ moment bounds on the original grid.
* Its **positive** 160th moment violates the fixed allowance at infinitely many dyadic $X$. In fact on those grids a single comparison contributes $\gg X^{40/41}$ after normalization by $X^{1/4}$.

The observable is a modified Fourier expansion. In particular $\widetilde A(x)$ does **not** equal $1+\sum_{m\le x}r'(m)$. This gives a concrete test for proposed proofs that separate the arithmetic and spectral constraints.

## 1. Scales and sample selection

Take $N=2^{20j}$, $M=N^2$, $T=N^{41/20}$, $X=T^2$, and $h=T/(2N)$. The integer $j$ will range over a sufficiently late geometric sequence doubling at each step. The width $h$ is an eligible power of two for the actual $\delta$ grid once $j$ is large. Work on $M<m\le2M$. The weights available for change are
$$
 c_m=2r_2(m/25)[25\mid m,\ 125\nmid m]
     =2r_2(m/25)-4r_2(m/125)+2r_2(m/625),
$$
with zero off integral arguments. This follows from the factor $e+1$ at $5^e$ in the [Gaussian divisor formula](../cassidy_tournament_20261229/MASK.md). Thus $c_m$ is divisible by 8 and on its support it equals $2r_2(m)/3$. Also $\sum c_m\asymp N^2$ by the ordinary disk area estimate and $c_m\ll_\epsilon N^\epsilon$.

Group the indices with $c_m>0$ by its exact value. Within each group cut consecutive entries in increasing order into blocks of $K=\lfloor N^{19/20}\rfloor$ indices with a possible last shorter block. The total number of blocks is $O(N^{21/20})$. On this scale we choose a center $y$ divisible by $h$ with $X\le y\le1.1X$, and put $t_0=\sqrt y$. Write
$$
            p_m(t)=\cos(2\pi t\sqrt m-3\pi/4).
$$
We can ensure both
$$
 \left|b_h(A;y)\right|/X^{1/4}\le1,\qquad
       \sum_{\text{blocks }J}\left|\sum_{m\in J} c_m p_m(t_0)\right|
                                  \le N^{8/5}.                       \tag{1}
$$
There are $\asymp TN$ centers with square roots separated by $\gg1/N$. The [second moment](../cassidy_tournament_20261229/ENERGY.md) excludes $O(T\log^9 X)$ centers for the first test. For a polynomial $S(t)=\sum u_m e(t\sqrt m)$ on this band, $e(z)=e^{2\pi iz}$, the mean of its squared modulus over these centers is $O(\sum|u_m|^2)$. Indeed the frequencies have spacing $\gg1/N$, and the absolute Gram row sum on an interval of length $O(T)$ is $O(T+N\log N)$ by integrating exponentials. The same estimate applies to $S'/N$. On disjoint intervals of length comparable to $1/N$ the elementary bound
$$
 |S(t)|^2\ll N\int_{I_t}(|S|^2+N^{-2}|S'|^2)
$$
then gives the assertion, by integration of the derivative and Cauchy–Schwarz. Applying it to each block and Cauchy–Schwarz across the blocks bounds the mean of the second quantity in (1) by $O_\epsilon(N^{61/40+\epsilon})$. This is $o(N^{8/5})$, proving simultaneous selection.

## 2. Integer changes with zero block sums

Let $a=N^{-19/40}$. Independently for each index, set a temporary change $d_m^0$ equal to $c_m\operatorname{sgn}p_m(t_0)$ with probability $a|p_m(t_0)|$, zero otherwise. Its expectation is $a c_m p_m(t_0)$. In each block delete just enough nonzero changes of the majority sign to bring its sum to zero. All changes in a block have equal magnitude. Call the resulting integers $d_m$.

We may choose one outcome satisfying the following bounds.
$$
\begin{aligned}
 \sum|d_m^0|&\ll N^{61/40},&
 \sum|d_m-d_m^0|&\le N^{13/10},\\
 \max_{J}\sum_{m\in J}|d_m^0|&\le N^{12/25},&
 \sup_{\substack{I\text{ an interval of indices}\\0\le t\le 2T}}
 \left|\sum_{m\in I}(d_m^0-a c_m p_m(t_0)) e(t\sqrt m)\right|
 &\le N^{11/10}.
\end{aligned}                                                       \tag{2}
$$
Here $J$ denotes one block. For the first estimate use the expectation and Markov's inequality with a sufficiently large constant. The expected deletion cost is at most
$$
       a N^{8/5}+
       \sqrt{\#\{J\}\,a\sum c_m^2}
           \ll_\epsilon N^{9/8}+N^{103/80+\epsilon}
           =o(N^{13/10}),
$$
by (1) and the sum of standard deviations. The other two bounds have probability tending to one. For independent centered real variables bounded in modulus by $b_i$, the probability of exceeding $v$ in absolute value is at most $2\exp(-v^2/(2\sum b_i^2))$. This follows by bounding the exponential on $[-b_i,b_i]$ by its secant, using $\cosh z\le e^{z^2/2}$ and optimizing. For the block bound use $K$ terms and mean $O_\epsilon(N^{19/40+\epsilon})$ with $\epsilon<1/200$. For the uniform bound apply the same estimate to real and imaginary parts on a mesh of spacing $N^{-5}$, leaving a factor two of slack. There are only polynomially many intervals and mesh points. The derivative is $O_\epsilon(N^{3+\epsilon})$, giving the continuous bound.

The support and congruence claims follow. A prefix meets at most one incomplete block of each value of $c_m$. Thus any interval of indices has signed change $O_\epsilon(N^{12/25+\epsilon})$ by (2). Taking $\epsilon<1/100$ proves the stated summatory bound even across scales, since complete bands contribute zero. The probabilistic choice is made once for each band, not separately for different moment orders.

## 3. The change has a positive shell spike

Write
$$
 S_N(t)=\sum_{M<m\le2M} d_m m^{-3/4}e(t\sqrt m),\qquad
 D_N(x)=\pi^{-1}x^{1/4}\Re\big(e(-3/8)S_N(\sqrt x)\big).
$$
For any subinterval of this sum we have
$$
 |S_N(t)|\ll N^{1/40}\quad(t\ge0),\qquad
 |S_N(t)|\ll N^{-11/320}\quad(0\le t\le T/2).                        \tag{3}
$$
The first bound follows from the absolute sum. For the second, (2) and partial summation show that the deletion and sampling errors cost $O(N^{-1/5})$. The expectation has the two phases $t\pm t_0$, both of magnitude comparable to $T$. The fourth-derivative bound (5) of [the gap proof](FOURIER.md#2-fourier-proof), with the three fixed dilations defining $c_m$, gives $O(N^{1/40-19/320})$ as claimed.

For the **whole** band we can require in addition
$$
                 \sup_{0\le t\le3N^{3/5}}|S_N(t)|\ll N^{-4/25}.       \tag{4}
$$
Here is one extra condition imposed when choosing $t_0$ in (1). At a fixed $t$ the temporary expectation $F(t)=a\sum c_m p_m(t_0)m^{-3/4}e(t\sqrt m)$ is a sum in $t_0$. Averaging $|F(t)|^2+|F'(t)/N|^2$ over candidate centers costs $O_\epsilon(N^{-39/20+\epsilon})$ by the same sample estimate as in (1), since $a^2\sum c_m^2m^{-3/2}\ll_\epsilon N^{-39/20+\epsilon}$. Integrate this bound over $[-1,3N^{3/5}+1]$ and multiply by $O(N)$ to bound the expected squared supremum, by the elementary interval inequality used above. The result is $O_\epsilon(N^{-7/20+\epsilon})=o(N^{-8/25})$. Thus all but a vanishing fraction of the centers satisfy the extra condition. The $O(N^{-1/5})$ rounding error still fits (4).

At the selected center write $s_m=\sqrt m/N$, $\lambda=t_0/T$. Uniformly for $1\le\lambda\le\sqrt{1.1}$, the two neighboring phases differ from the central phase in radians by
$$
            \pm\pi s_m/(2\lambda)+O(1/(NT)).
$$
The amplitude ratio is $1+O(1/(NT))$. Hence up to $o(1)$ the normalized comparison of $D_N$ is
$$
   \frac{b_h(D_N;y)}{X^{1/4}}
    =\frac{\lambda^{1/2}}{\pi}
     \sum_m d_m m^{-3/4}p_m(t_0)
           \big(2-2\cos(\pi s_m/(2\lambda))\big)+o(1).
$$
The expression in parentheses is uniformly positive and smooth on the band. Replacing $d_m$ by its temporary expectation costs $O(N^{-1/5})$, using (2) at $t_0$ and partial summation. The result is $\gg N^{1/40}$ because $\sum c_m p_m(t_0)^2\gg N^2$. For the latter, expand the cosine square and apply the same bound (5) to the doubled phase. This gives a **positive** imbalance.

## 4. One observable on all scales

Choose the sequence $N_j=2^{20\cdot2^j}$ starting sufficiently late. At all other indices set $d_m=0$. Define
$$
                  \widetilde A(x)=A(x)+\sum_j D_{N_j}(x).
$$
The sum converges locally uniformly in its added terms by (3). In the normalized truncated circle formula at radius $t=\sqrt x\ge2$ with cutoff $2\le U\ll x$, the omitted added bands cost
$$
                       O(1+\sqrt{t/U}).
$$
Indeed the bands with $T>2t$ have summable upper bounds by (3). The remaining ones have $N^{1/40}=\sqrt{T/M}\le\sqrt{2t/M}$ and $2M>U$ if they meet the tail. Their geometric sum has the required bound. Combining this with the usual remainder for the disk, the unnormalized formula therefore holds with $r'$ in place of $r_2$ and error $O_\epsilon(x^{1/2+\epsilon} U^{-1/2})$ **for $U\le\sqrt x$**. For larger cutoffs this calculation gives the normalized error $O_\epsilon(x^\epsilon(1+\sqrt{t/U}))$. We only use the former range for large values. The factor $1/\pi$ and the cosine phase in $D_N$ agree with [Ivić–Sargos (1.15)](https://arxiv.org/pdf/math/0411537#page=5).

On the selected grids the earlier changes together cost $O(N^{1/80})$ by the first estimate of (3), since the preceding scale is $\sqrt N$. All later ones cost $o(1)$. The original contribution is bounded by (1). Consequently
$$
   \frac{b_h(\widetilde A;y)}{X^{1/4}}\gg N^{1/40},\qquad
   \left(\frac{[b_h(\widetilde A;y)]_+}{X^{1/4}}\right)^{160}
                \gg N^4=X^{40/41}.
$$
This exceeds $X^{1/2+\delta}$ by a power.

### The lower moments survive

In fact the perturbation alone has grid $p$-th power sum $O_p(\sqrt X)$ for $2\le p\le2\pi$. To check all dyadic scales, now let $R=\sqrt X$ be arbitrary. For one added band,
$$
       \sum |d_m m^{-3/4}|^2\ll_\epsilon N^{-59/40+\epsilon}
$$
by (2), using $\max |d_m|\ll_\epsilon N^\epsilon$. On a radius interval of length $O(R)$ the integral of $|S_N|^2+N^{-2}|S_N'|^2$ is at most the last bound times $O(R+N\log N)$ by the frequency spacing estimate. For a single width this gives
$$
 \sum_y |b_h(D_N;y)/X^{1/4}|^2
            \ll_\epsilon (R+N)N^{-19/40+\epsilon}.                  \tag{5}
$$
For $h\ge R/N$ use the three individually shifted lists with sample spacing $\gg1/N$ in radius and the interval inequality of section 1. For $h<R/N$, use the derivative selection from [the sixth-moment proof](MOMENTS.md#sampling-at-either-side-of-the-natural-width). It costs $O(R/(Nh))$ lists and gains $(Nh/R)^2$ on the squared value. The same integral estimate applies to the derivative polynomial $S_N'/N$ and its scaled derivative, whose coefficients are bounded by a constant multiple of the originals. The amplitude derivative is smaller. This proves (5).

For $N\le R$ use (5) and the sup bound $O(N^{1/40})$ on the other $p-2$ factors. To sum also over widths, the previous derivative argument saves a factor $Nh/R$ when $h<R/N$. For $h\ge R/N$ there are only $O(1+\log N)$ widths. The resulting $p$-th power sum is $O_p(R N^{-1/4})$ for small enough $\epsilon$. For $R<N\le R^{5/3}$ use (3) for a bounded supremum and (5) to obtain $O_\epsilon(N^{21/40+\epsilon}\log R)$, a power saving on $R$. For $N>R^{5/3}$ use (4) on the $O(R^{3/2})$ total comparisons to get $O_p(R^{3/2}N^{-4p/25})$. This too saves a power since $p\ge2$. Summing the $p$-th roots by the triangle inequality over the lacunary scales proves the claim. Hence the lower moment statements for the actual disk hold for $\widetilde A$ as well.

### The local law survives

For any annulus of indices $(M',2M']$ write $N'=\sqrt{M'}$. At most one late modified band meets it and then $N'\asymp N$. By partial summation using the prefix bound, the change of the normalized Fourier transform in (3) of [the gap proof](FOURIER.md) is $O((1+|\xi|)N^{-3/2})$. On all frequencies it is $O(N^{-19/40})$ by the absolute bound. Hence the low-frequency estimate and the high-frequency estimate (4) of that proof continue to hold, as does the bound on single masses. Its proof of the local limit now applies unchanged. Positive exact-diagonal bounds are also preserved up to a constant for each fixed order by pointwise domination. The sequence changes no zero of $r_2$ and none of its residues modulo eight.

The indispensable information omitted here is the direct use of the **same** integer counts on the physical side and the dual side. In our model the direct prefix change is much smaller than $X^{1/4}$, while the dual change produces the displayed spike. Correspondingly this construction excludes a route to high powers using just the listed estimates, and gives no lower bound for the true disk discrepancies.
