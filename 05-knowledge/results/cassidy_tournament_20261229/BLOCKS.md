# Hardy's exponent from one-sided comparisons of adjacent shells

**PROVED reduction.** Let $t$ be the **squared** radius and put
$$
 A(t)=\#\{(m,n)\in\mathbb Z^2:m^2+n^2\le t\},\qquad f(t)=A(t)-\pi t .
$$
We use [Hardy's circle conjecture in the radius convention of Lester and Wigman](https://londmathsoc.onlinelibrary.wiley.com/doi/full/10.1112/jlms.12977), equivalently $f(t)=O_\epsilon(t^{1/4+\epsilon})$ for every $\epsilon>0$. Take $\delta=1-\rho$ from the Jacobi series. Everything here works for **any fixed** $0<\delta<1$.

For each sufficiently large dyadic $X$ put
$$
 L=2^{\lfloor(\log_2 X)/4\rfloor},\qquad
 H=2^{\lfloor\log_2(\delta\sqrt X)\rfloor},\qquad k=\log_2(H/L).
$$
Use $h=L,2L,\ldots,H$ in powers of two, and centers $y$ divisible by $h$ in $[X-8H,2X+8H]$. Define
$$
 B_X=\max_{h,y}\big[\underbrace{A(y)-A(y-h)}_{\text{inner shell}}
              -\underbrace{(A(y+h)-A(y))}_{\text{outer shell}}\big]_+ .
$$
Both shells have area $\pi h$. This test uses only integer comparisons. There is **no absolute value** and no test on the reverse difference. Across all scales the number of comparisons is $O(X/L)=O(X^{3/4})$.

Then
$$
 \boxed{\ \sup_{X\le t\le2X}|f(t)|
     \ll_\delta (\log X)^2\big(X^{1/4}+B_X\big).\ }                    \tag{1}
$$
Consequently Hardy's conjecture is equivalent to $B_X\ll_\epsilon X^{1/4+\epsilon}$ for every $\epsilon>0$. The converse follows just by subtracting, since the linear main term cancels. The open estimate concerns excess in the inner shell only.

## An unconditional first mean

For any fixed planar lattice $\Lambda$ of covolume $v$ the same proof works with $A$ counting its points and main term $\pi t/v$. Here is the first mean needed below, including its proof.
$$
            \int_0^T f(t)\,dt=O_\Lambda(T^{3/4})\qquad(T\ge1).        \tag{2}
$$
Write $g(z)=(1-|z|^2)_+$, $R=\sqrt T$. The integral of $A$ is the lattice sum of $R^2g(z/R)$. Its zero frequency divided by $v$ gives the integral of the main term, since $\int g=\pi/2$. At frequency $\xi$ the Fourier transform is $R^4\widehat g(R\xi)$. By slicing perpendicular to $\xi$,
$$
 \widehat g(\xi)=\frac43\int_{-1}^1(1-u^2)^{3/2}e^{-2\pi i|\xi|u}\,du
                  \ll (1+|\xi|)^{-5/2}.
$$
For $s=|\xi|\ge2$, integrate twice by parts. The function and first derivative vanish at both ends. The second derivative is $O(d^{-1/2})$ at distance $d=1-|u|$ from the endpoints, and its derivative is $O(d^{-3/2})$. In the remaining integral the two ends of length $1/s$ cost $O(s^{-1/2})$ and one further integration by parts on the middle costs the same. This gives the stated bound. The continuous lattice periodization has absolutely summable Fourier coefficients, hence equals its Fourier series by uniqueness, or by averaging against the product Fejér kernels in lattice coordinates. Evaluating at zero, the nonzero terms cost
$$
             O_\Lambda\left(R^{3/2}\sum_{0\ne\xi\in\Lambda^*}|\xi|^{-5/2}\right)
             =O_\Lambda(T^{3/4}).
$$
Convergence follows from the $O_\Lambda(U^2)$ dual points of norm at most $U\ge1$, by bounding lattice coordinates. This proves (2).

In particular the genuinely different third counting problem $m^2+mn+n^2\le t$ uses the triangular lattice with $v=\sqrt3/2$. The same reduction (1) holds for its error relative to $2\pi t/\sqrt3$.

For the hyperbolic boundary $mn\le t$ in positive integers use
$$
 A(t)=\sum_{n\le t}d(n),\qquad M(t)=t\log t+(2\gamma-1)t+1/4,\qquad f=A-M .
$$
**CITED.** Voronoi's first mean, stated on the [first page of Jia, Cai and Zhai](https://www.impan.pl/shop/en/publication/transaction/download/product/92123#page=1), gives $\int_1^T f(t)\,dt=O(T^{3/4})$. The $1/4$ in $M$ removes the linear drift of the primitive and has no effect on second differences. Thus (1) also holds for the Dirichlet divisor problem. The reductions apply separately and do not prove that the three conjectures imply one another.

## Why the one-sided bound controls both signs

Use any of the three main terms $M$. On $[X/2,3X]$ we have $|M'|\ll\log X$ and $|M''|\ll1/X$. Put
$$
 d_h(y)=2f(y)-f(y-h)-f(y+h),\qquad B=B_X+O(1)
$$
where the additive constant is chosen nonnegative so $d_h(y)\le B$ on all tested centers. This is possible because $h^2/X\le1$. For $0\le u\le2L$, monotonicity of $A$ gives
$$
                       f(t)\le f(t+u)+O(L\log X).                  \tag{3}
$$
Write $E=X^{1/4}\log X+(k+1)B$, allowing constants depending on $\delta$ and the chosen problem.

**An upper bound at multiples of $H$.** At a multiple $y$ of $H$ in $[X-5H,2X+5H]$, replace $f(y)$ by the average at $y\pm H$ plus $B/2$. Repeat at the new centers with steps $H/2,H/4,\ldots,L$. Every center lies on its required grid. The endpoints are equally weighted at
$$
                  y-2H+L+2jL,\qquad 0\le j<2H/L.
$$
Indeed these are the signed binary sums, each occurring once. The accumulated error is $(k+1)B/2$. By (3) each endpoint sample is at most its forward mean over length $2L$ plus $O(L\log X)$. These intervals tile an interval of length $4H$. Its mean is $O_\delta(X^{1/4})$ by (2). Hence $f(y)\ll_\delta E$ from above.

**A lower bound at the same spacing.** For a multiple $y$ in $[X-4H,2X+4H]$, interpolate on $[y,y+H]$. At each successive midpoint the tested inequality gives an upper bound by the mean of the two endpoints plus $B/2$. After $k$ subdivisions all $L$-grid values lie below the linear interpolation of $f(y),f(y+H)$ plus $kB/2$. Put $m=H/L\ge2$. By (3) applied toward the right endpoint of each small interval,
$$
 -O_\delta(X^{1/4})
 \le \frac1H\int_y^{y+H} f(t)\,dt
 \le \frac{m-1}{2m} f(y)+\frac{m+1}{2m} f(y+H)+O(E).
$$
The upper bound just proved for $f(y+H)$ and the coefficient at least $1/4$ force $f(y)\ge-O_\delta(E)$.

**Passing the lower bound to finer scales.** We now have $|d_H(y)|\ll_\delta E$ on the coarse centers within $[X-3H,2X+3H]$. Use the exact identity
$$
 d_{2h}(y)=d_h(y-h)+2d_h(y)+d_h(y+h).                              \tag{4}
$$
If the left side is at least $-D$ and each term before weighting is at most $B$, then each is at least $-D-3B$. Every $h$-center is either a $2h$-center or one step from one. Tracing parents to spacing $H$ moves a center by less than $H$. Thus on $[X-H,2X+H]$ all tested $d_h$ have absolute value $O_\delta(E+kB)=O_\delta(E)$. Interpolating again, now from both sides, bounds the fine grid by $O_\delta((k+1)E)$. Between grid points, (3) applied from the left and toward the right gives the same bound on the whole interval. This proves (1).

## A fixed exponent that really would bootstrap

**CONDITIONAL.** Define
$$
 G_X=1+X^{-1/4}\sup_{X\le t\le2X}|f(t)| .
$$
Suppose the one-sided imbalance admits a power saving relative to the actual largest normalized discrepancies nearby. More precisely, assume the following **OPEN** estimate holds with $K$ independent of $X$.
$$
     B_X\le K X^{1/4}\big(\max\{G_{X/2},G_X,G_{2X}\}\big)^\rho ,
               \qquad \rho=1-\delta<1 .                             \tag{5}
$$
Indeed with $g_m=\log G_{2^m}$, (1) gives $g_m\le C+2\log m+\rho\max_{|j-m|\le1}g_j$. Iterate $\lfloor m/2\rfloor$ steps. All visited indices lie between $m/2$ and $3m/2$, and $g_j=O(j)$ by the trivial polynomial bound on counts. Thus
$$
 g_m\le\frac{C+2\log(3m/2)}{1-\rho}+O(m\rho^{\lfloor m/2\rfloor}),
 \qquad G_X\ll_{\rho,K} (\log X)^{2/(1-\rho)} .
$$
This yields every positive $\epsilon$. The number $1-\rho$ plays two logically different roles here. It selects a fixed coarse shell width in (1). It measures the strength of a required nonlinear saving in (5). No contraction has been proved for the actual shell counts.

## Why one fixed epsilon, or too few endpoints, can miss a spike

**PROVED in the abstract counting model.** Start with the monotone integer staircase $A_0(t)=\lfloor t\rfloor$ and $M(t)=t-1/2$. At a sparse sequence of large dyadic scales $X$, add to $A_0$ an integer tent supported inside $[X,2X]$, rising in unit steps to $\lfloor X^\alpha\rfloor$ and falling in unit steps to zero. Use integer endpoints and make the tents constant on each $[n,n+1)$. Choose $1/4<\alpha<3/8$. The modified count is nondecreasing. The primitive of the error is still $O(T^{3/4})$, since the tent areas have sum $O(T^{2\alpha})$ up to $T$ and the baseline primitive is bounded. The error is $O(t^\alpha)$ but exceeds the conjectural bound at any $\epsilon<\alpha-1/4$. In particular one can choose $\alpha=1/4+\delta$ for the indicated numerical $\delta$.

More generally suppose a predetermined family of endpoint tests samples only $O(X^{3/4-\sigma})$ distinct points in $[X,2X]$ for some $0<\sigma<3/4$, counting all tests even from neighboring scales. There is a gap of length $\gg X^{1/4+\sigma}$. Taking $\alpha<1/4+\sigma$ as well, put a tent inside such a gap at each selected scale. Every sampled value stays unchanged. This makes the exponent $3/4$ of the number of comparisons in (1) optimal up to powers $X^{o(1)}$ for tests with boundedly many endpoints using only monotonicity and the first mean. The examples are abstract staircases. They do not model the multiplicative restrictions on a sum of two squares or a product of two integers.
