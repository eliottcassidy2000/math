# The fixed moment budget on Cassidy returns without logarithmic loss

**PROVED.** At every fixed even order $p\ge4$, including $160$,
the summed Fourier band test and a positive shell test on the
original angular returns have the same fixed power budget in
both directions. The modification is to sample the same return
centers at every width and weight each width by its reciprocal.
Averaging the offset in the squared-radius grid explains the weight
and removes the logarithm in the [aligned test](BANDS.md).
The bound for the remaining bands themselves is **OPEN**.

Use $X,R=\sqrt X,L,H,d_h,Y_p$ from [the band proof](BANDS.md),
so $X$ is dyadic, $L\asymp\sqrt R$, and the widths $h$ double
from $L$ to $H$. Set $J_X=[X-8H,2X+8H]$. The normalized comparison
for the true count $A$ is
$$
 d_h(y)=\frac{2A(y)-A(y-h)-A(y+h)}{\sqrt R}.
$$
The linear area cancels, so $d_h(y)=d_h(\lfloor y\rfloor)$ for
every real $y$ and integral $h$.

Use the [return indices](../../../research/torus-hardy-grid.md#addition-in-the-sampling-coordinate)
$$
 x_j=(\delta j)^{4/3},\qquad
 \mathcal A=\{j\ge1:1-\cos(2\pi j/C)\le\delta\},
$$
where $C$ is Cassidy's calibrated constant and $\delta=1-\rho$.
Define
$$
 B_p(X)=\sum_h\frac{L}{h}
       \sum_{\substack{j\in\mathcal A\\
                       \lfloor x_j\rfloor\in J_X}}
                          [d_h(x_j)]_+^p .
$$
The shifts by $\pm h$ in the three raw counts are applied to a
retained center. They need not pass the angular test themselves.
Write $B_p^*(X)$ for the sum over dyadic $X/32\le X'\le64X$ of
$B_p(X')$, with each block using its own parameters. Then
$$
 \boxed{\begin{aligned}
 Y_p(R)&\ll_{p,\epsilon} B_p^*(X)+R^{1+\epsilon},\\
 B_p(X)&\ll_{p,\epsilon} Y_p(R)+R^{1+\epsilon}.
 \end{aligned}}                                                   \tag{1}
$$
In particular the bound $O_p(R^{1+2\delta})$ for all large blocks
is equivalent for these two statistics, choosing $\epsilon<2\delta$.
By the comparison in [BANDS](BANDS.md#normalization-and-estimates)
the band statistic can also be written using the same $r_2$ in
the physical and spectral factors. No extra exponent allowance
is needed.

## Average over a common offset

First replace $B_p(X)$ by
$$
 U_p(X)=\sum_h h^{-1}\sum_{y\in J_X\cap\mathbb Z}[d_h(y)]_+^p .
$$
For an integer offset $a$, take the aligned shell energy with
$y\equiv a\pmod h$ at every width. Use the same $a$ on all the
neighboring dyadic blocks. The forward proof of (1) in
[BANDS](BANDS.md) applies unchanged, uniformly in $a$. Indeed the
indices for the sign contraction and for interpolation are now
$y=a+ih$. The two neighbors of each center, the parents at
$a+2ih$ and the midpoint tents all have exactly the same relative
positions. The first mean and interpolation error bounds there are
uniform in the absolute locations, and the same buffers contain the
shifted centers. Taking $a$ uniformly modulo the largest $H$ among
the blocks gives exactly
$$
                         Y_p(R)\ll U_p^*(X)+R^{1+\epsilon}.          \tag{2}
$$
In particular each width uses its own $1/h$ factor, since each
width divides the common modulus.

## Summable decay on both sides of the matching width

For the reverse direction use the same truncated formula as in
[BANDS](BANDS.md). Put
$G_M(y)=(y/X)^{1/4}S_M(\sqrt y)$, $s=R/\sqrt M$ and
$\Delta_h G(y)=2G(y)-G(y-h)-G(y+h)$. We claim
$$
 \left(\frac1h\sum_{y\in J_X\cap\mathbb Z}
                  |\Delta_h G_M(y)|^p\right)^{1/p}
 \ll_p \min\left((s/h)^{1/p},(h/s)^{1-1/p}\right)
                 (Y_p(R,M)+R^{-10})^{1/p}.                       \tag{3}
$$
Recall the band sampling estimate. On any $c/\sqrt M$-separated
set in $[0.9R,1.6R]$ the sum of the $p$th powers of $S_M$ or
$S'_M/\sqrt M$ is $O_{p,c}(Y_p(R,M)+R^{-10})$. Indeed a smooth
reproducing multiplier and its scaled derivative give convolution
majorants of $|S_M|^p$ with a rapidly decreasing kernel of width
$1/\sqrt M$. Summing the kernel over the separated sites costs
$O(\sqrt M)$, and the tail outside the region where $w\ge1$ is
negligible by the global polynomial bound on $S_M$.

If $h\ge s$, split **all** integer centers into $\lceil s\rceil$
residue classes. For each of the three common shifts $0,h,-h$,
taking square roots in one class gives spacing $\gg s/R=1/\sqrt M$.
The sampling estimate now costs $O(s)$ lists. Division by $h$
gives the gain $s/h$, including at coarse widths. This factor
was unavailable when every width used only one offset.

If $h<s$, choose a point in $[y-h,y+h]$ maximizing $|G'_M|$.
Bound the difference by $2h$ times that maximum. Splitting the
centers into $\lceil4s\rceil$ residue classes leaves spacing at
least $2s$ between chosen arguments in each class. Use
$$
             s|G'_M(u)|\ll |S_M(\sqrt u)|
                            +|S'_M(\sqrt u)|/\sqrt M
$$
and apply the same sampling estimate. After division by $h$ the
cost is $O((s/h)(h/s)^p)$, proving (3).

The minimum in (3), as a matrix indexed by $h,M$, has bounded
row sums and bounded column sums depending only on $p$. Indeed
successive $h$ differ by a factor two, and successive $s$ by a
factor $\sqrt2$. Thus the triangle inequality over the band
contributions at each width, followed by weighted Hölder using
the row sums and then summing the columns, costs only
$O_p(Y_p(R)+1)$ in the $p$th power. At sites where $|d_h|$ is
above twice the $O_\eta(R^\eta)$ truncation error this proves
the needed bound.

For smaller values use
$$
       \sum_h h^{-1}\sum_{y\in J_X\cap\mathbb Z}|d_h(y)|^2
                                      \ll_\eta R^{1+\eta}.        \tag{4}
$$
This is the [separated-grid second moment](../cassidy_tournament_20261229/ENERGY.md#2-sampling-a-sparse-grid-without-averaging-its-phase)
averaged over offsets. Bounding the remaining $p-2$ factors by
$O_\eta(R^\eta)$ with $\eta$ sufficiently small proves
$U_p(X)\ll_{p,\epsilon}Y_p(R)+R^{1+\epsilon}$. It also proves
this upper bound with absolute values in $U_p$.

## Snap the integer centers to the angular returns

The retained integers $z=\lfloor x_j\rfloor$ in $J_X$ have
successive spacings comparable to $L$, and the endpoint gaps
are $O(L)$. In fact the derivative of $(\delta j)^{4/3}$ is
comparable to $\sqrt R$ in the block. The angle test has bounded
gaps because the rotation is irrational and the inverse translates
of the open acceptance arc cover the compact circle.

Assign each integer $y$ to its nearest retained $z(y)$, breaking
ties toward the left. Let $m_z$ count the assigned integers.
Then $m_z\asymp L$, including at the first and last sites. The
divisor bound $r_2(n)\ll_\eta R^\eta$ on the comparable range
implies
$$
             |d_h(y)-d_h(z(y))|\ll_\eta R^\eta .
$$
The second moment (4) still holds with $z(y)$ replacing $y$.
To see this, for each offset modulo $h$, split its centers into
$O(1)$ lists so the snapped centers have spacing at least $h$
within each list. This is possible since $|z(y)-y|=O(L)=O(h)$.
Apply the separated-grid estimate to each list and average as
before.

The two positive-part $p$th power sums with arguments $y$ and
$z(y)$ therefore each bound the other up to a fixed factor and
$O_{p,\epsilon}(R^{1+\epsilon})$. Where the larger positive
part exceeds twice the snapping error, it is at most twice the
other. Else use the second moment of the larger term and bound
the other $p-2$ factors by the error scale. The snapped sum uses
$m_z/h\asymp L/h$ at each site. This proves (1).

**Adaptive variant.** The same proof works with any chosen subset
whose maximum gap including endpoints is $L R^{o(1)}$ if the
actual weights $m_z/h$ are used. In the second-moment argument
the number of separated lists becomes $R^{o(1)}$, which fits the
small-value allowance. On the large values the comparison factor
remains fixed. This includes the
[adaptive shared returns](../../../research/torus-hardy-exceptions.md#an-adaptive-choice-of-depth-that-preserves-every-power-sized-peak)
on the dyadic index blocks meeting the specified range.
