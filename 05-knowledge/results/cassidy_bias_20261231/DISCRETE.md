# Cancellation on the original discrete grid

**PROVED.** Use the [permanent lists](../cassidy_peaks_20261230/UNWEIGHTED.md#one-allocation-with-private-primes-even-across-scale-ranges) and the original integer signs, without any added phases. Put
$$
 X=j^{11}/H,\quad T=\sqrt{jH},\quad
 r=T\sqrt X/H=X/j^5,\quad j^7/16\le H\le 2j^{11}.
$$
Take an interval of $N$ admissible integer rows in $[H,2H)$ and write $R=NT/H$. For any two different colors, almost surely, uniformly over all intervals and colors,
$$
 \boxed{\quad \frac{|\sum_h D_i(h)D_a(h)|}{N\sqrt X}
                 \ll_\epsilon j^\epsilon (X^{-1/8}+1/R) .\quad}       \tag{1}
$$
This gives the full inverse-length power from [continuous radius](CONTINUOUS.md), up to a subpower and a term for sampling. The estimate there for arbitrary displacement in a cell remains useful because the argument here requires the exact centers. One can also take any subsets of the two lists and activate each label on its own interval of rows.

The two points enabling (1) are the complete sum of absolute inverse gaps from the continuous proof and a count of near-integer derivatives when high harmonics are sampled. The latter count needs care since the labels in **one** color can share primes.

## Conditional counting

It is enough to prove (1) for integer $H$ up to constant changes of the endpoints of the comparable ranges. Rounding $H$ to a positive integer changes all scales by bounded factors. Take $X$ large. Write $\lambda=N/H$ and $U=X^{5/8}$. On a dyadic block $|k|\asymp K$ with $K\ge1$ put $B=Kr$. For two blocks use $|l|\asymp K'\le K$ and $B'=K'r$. In the estimates below $B$ is at least a fixed positive constant. At the left endpoint $h_0$ consider the phases
$$
        f(h)=\sqrt{jh}\,(k\sqrt m-l\sqrt n),
        \qquad f_1(h)=\sqrt{jh}\,k\sqrt m .
$$
The labels are in $(X/2,2X]$. In $f$ use one in each color, in $f_1$ just the first list. We count the choices with $\|f'(h_0)\|\le z$ or $\|f_1'(h_0)\|\le z$ for $0<z\le1$, where bars with double strokes denote distance to the nearest integer. **Average** the counts over the harmonics in the indicated blocks, continuing to sum over labels. Uniformly for dyadic $z\ge 1/H$ and harmonics up to $X^2$, the counts are bounded almost surely by $O_\epsilon(j^\epsilon)$ times
$$
 \begin{array}{ll}
       Xz+B+\sqrt{BXz/B'},&\text{two colors},\\
       \sqrt X z+\sqrt{Br},&\text{one color}.
 \end{array}                                                       \tag{2}
$$

To prove this, take any fixed positive integer moment of a count, and expand in ordered tuples. Condition sequentially on inclusion of the labels in preceding slots of a term. The product $D$ of these labels is polynomial in $j$ for the fixed moment. At a new label $m$, the primes it shares with $D$ are already assigned. Remaining primes are independent, each with probability $\Lambda/\sqrt p$ of assignment to the required range and color. The rounding factor for a new label is $(2/\Lambda)^{\omega(m)}$. Thus for $d=(m,D)$ the conditional probability is $\ll_\epsilon j^\epsilon\sqrt{d/X}$ by the divisor bound. This holds also for a repeated label, where $d=m$. In the two-color case labels sharing any prime with each other are impossible. For the rest multiply the two bounds, writing $e=(n,D)$. There are $j^{o(1)}$ choices of divisors $d,e$ for each fixed moment order.

For given $d,e$ count all multiples. With $n$ fixed the derivative at $h_0$ as a function of $m$ is monotone with slope of magnitude $\asymp B/X$ and range $O(B)$. Thus $O(Xz/d+B)$ multiples of $d$ qualify, for each of $O(X/e)$ choices. After the probability weights this costs at most a constant times
$$
       Xz+B\sqrt{d/e}.
$$
Reversing the variables gives $O(Xz(1+1/B')+(1+B')\sqrt{e/d})$. Take the smaller of the two, retaining $O(Xz)$ separately. The remaining cost is at most a constant times
$$
       \sqrt{B\sqrt{d/e}\,Xz/B'}+\sqrt{B(1+B')}
$$
if $d\le e$, which fits (2). For $d>e$ the careful bound is obtained by retaining the $1/\sqrt{de}$ from the main terms. The extra term of the reversed estimate is $Xz/(B'\sqrt{de})$. Its geometric mean with $B\sqrt{d/e}$ is at most $\sqrt{BXz/B'}$ as well. This gives (2) for all divisors.

For one color, the same $m$ count after its probability weight costs $O(\sqrt X z+B\sqrt{d/X})$. For fixed $m$, the derivative is linear in $k$ with step comparable to $r$, so $O(B+Kz)$ harmonics qualify. Dividing by $K$ gives the alternative $O(\sqrt X z+r\sqrt{X/d})$. Take the geometric mean of the residual terms. The averaging over harmonics here is necessary.

This proves a conditional first-moment bound at every slot of the expansion, uniform over the preceding choices. Iteration bounds each fixed moment by the corresponding power of (2) up to $j^{o(1)}$. There are polynomially many tests at each $j$. For any fixed $\epsilon$ take the moment sufficiently high for Markov's inequality to give a summable bound after the union. Intersect over a sequence of decreasing $\epsilon$ to prove (2).

## The cost of sampling the harmonics

Smooth the periodic sign with the bump of radius $1/U$ in [the sign matrix proof](SIGNS.md#sparse-pairs). Its coefficients on a $K$-block have absolute values $\ll_A K^{-1}(1+K/U)^{-A}$. The error is dominated by the nonnegative jump majorant there, with constant coefficient $O(1/U)$ and the same upper bound for the other coefficients. The product error can be bounded by a sum of the two single-label errors since both the smoothed and unsmoothed signs are bounded by one.

Work first with $H^{-1}\sum_h$ and divide the color product by $\sqrt X$. The total number of active labels in each color is $O(\sqrt X)$ by the two extreme row bounds for the moving windows, or by the [dyadic count estimate](SPARSE.md#three-hilbert-space-estimates) for arbitrary activation intervals. Thus the mean coefficient of the jump majorants costs $O(\lambda\sqrt X/U)=O(\lambda X^{-1/8})$. In handling a single nonconstant jump majorant we may bound the number of terms in the other color trivially and sum this nonnegative majorant over the whole interval for every possible first label. This cancels the factor $1/\sqrt X$ up to constants.

For harmonics with $|f'(h_0)|$ below a sufficiently small constant, the [first derivative estimate](SIGNS.md#phase-estimates) costs $O(1/(T|k\sqrt m-l\sqrt n|))$. By the [inverse gap sum](CONTINUOUS.md#proof-by-inverse-gaps) the total normalized contribution is $O((\log j)^9/T)$. The same single-label calculation costs $O(1/T)$ using $\sum_{k\ne0}k^{-2}<\infty$. All active intersections are intervals.

For the remaining harmonics sort $|f'(h_0)|$ into dyadic sizes $C$ between a positive constant and $O(B)$. For the single-label case $C\asymp B$. Then $|f''|\asymp C/H$ on the interval. For
$$
                       z_0=C\lambda+\sqrt{C/H},
$$
use the second derivative test on pairs with $\|f'(h_0)\|\ll z_0$. It costs $O(z_0/\sqrt{HC})$ per pair in the $H^{-1}$ normalization. When $z_0$ exceeds a constant simply include all pairs. Otherwise at distances $z$ greater than a sufficiently large multiple of $z_0$, use the first derivative test with distance from the nearest integer $\gg z$ throughout the interval. Its cost $O(1/(Hz))$ applies by splitting into the relevant interval between integers. Since $z_0^2\ge C/H$, summing (2) over these larger dyadic distances costs, up to logs, at most the same bound as evaluating (2) at $z_0$ times $1/\sqrt{HC}$.

More explicitly the contribution in the two-color case is bounded, up to $j^\epsilon$ and the harmonic decay factors, by
$$
       \frac{X z_0+B+\sqrt{BXz_0/B'}}{\sqrt{XHC}} .                 \tag{3}
$$
For $z_0>1$ this uses the trivial count $O(X)$ times $z_0/\sqrt{HC}$, already included. In the one-color case the analogous expression is
$$
              \frac{\sqrt X z_0+\sqrt{Br}}{\sqrt{HB}}.               \tag{4}
$$

Here are all parameter checks for $K,K'\le U$. Larger blocks through $X^2$ pay polynomial powers of $1+K/U$, absorbed in the arbitrary harmonic decay. Use $j\gg X^{1/4}$, $H=j^{11}/X$, $T=j^6/\sqrt X$ and $r=X/j^5$.

* The first term in each display costs $O(\lambda\sqrt{XUr/H}+\sqrt X/H)$. We have $\sqrt{XUr/H}\ll X^{-3/16}$ and $\sqrt X/H=r/T\ll1/T$.
* The second term in (3) costs $O(Ur/\sqrt{XH})=O(1/T)$ since $Ur\sqrt{j/X}\ll1$. In (4) use $\sqrt{r/H}\ll1/T$ since $rj\ll1$.
* The last term in (3) costs $O(\sqrt{U\lambda/H}+\sqrt U H^{-3/4})$. The first summand is $O(\lambda X^{-1/8}+1/T)$ by $UT/H\ll X^{-1/8}$ and the arithmetic-geometric mean inequality. The second is $O(1/T)$ by $\sqrt U T\ll H^{3/4}$.

The tails above $X^2$ may be dropped with error $O(X^{-10}\lambda)$ by taking enough derivatives of the smooth kernels. Summing proves the bound $O_\epsilon(j^\epsilon(\lambda X^{-1/8}+1/T))$. Divide by $\lambda$ to obtain (1).

**Boundary.** At $T\asymp X^{41/40}$, $H/T\asymp X^{37/48}$. The signed product has a power saving over $\sqrt X$ on every interval longer than $X^{37/48+\eta}$ for fixed $\eta>0$. A peak of the original smooth band need persist only over radius width comparable to $X^{-1/2}$, or order $X^{13/48}$ rows at this scale. A signed bound at the longer scale permits this. Even a perfect continuous inverse-gap estimate demands additional information to go further. On any interval starting at zero of length $1/(8\sqrt{2X})$ with fixed active labels, every sign is positive. A shorter-scale argument must use the large location of the actual radii or a further arithmetic restriction.
