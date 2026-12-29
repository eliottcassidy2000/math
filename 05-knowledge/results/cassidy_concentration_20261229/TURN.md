# A full turn in the moment exponent

**PROVED using the cited results of Heath-Brown, Huxley, Ivić and Sargos.** Write $R=\sqrt X$ and $\delta=1-\rho$ from the [period-12 Jacobi model](../cassidy_tournament_20261229/ANGLE.md). Use exactly the grid and $Z_h(y)=|2A(y)-A(y-h)-A(y+h)|/X^{1/4}$ in [the sixth moment](MOMENTS.md). For the ordinary disk count, the divisor count, $A_{\rm circ}=G+G(\cdot/3)$, $D_*$, and $P_0,P_1$ in [the switch table](../cassidy_tournament_20261229/ENERGY.md), we have
$$
 \boxed{\displaystyle
      \sum_{h,y} Z_h(y)^{2\pi}
        \ll_\epsilon X^{1/2+\delta_*+\epsilon},\qquad
      \delta_*=\frac5{276}\left(2\pi-\frac{214}{35}\right)
          =0.00305977523358\ldots < \delta.}                         \tag{1}
$$
In particular the bound with the **fixed** exponent $1/2+\delta$ follows with no further epsilon. Our proof works for every real moment order
$$
              2\le p<\frac{214}{35}+\frac{276}{5}\delta
                    =6.28324521112490\ldots .
$$
This covers $2\pi=6.28318530717958\ldots$ by a small positive margin. This endpoint describes the combination of two estimates used below. There is no claim of an optimal exponent or an intrinsic singularity at $2\pi$. A full turn measured in tournament units would give the much larger exponent $80C$, outside this argument.

## A reciprocal phase in the Gram estimate

Use the notation $S(t),W,K$ from [the sixth moment](MOMENTS.md#a-gram-estimate-at-each-frequency-scale). The smooth weight is important. For $k=8,9$ set
$$
 u_k=\frac{2}{(k-1)^2(k+2)},\qquad
 b_k=\frac12-\frac{3k-2}{k(k-1)(k+2)}.
$$
For $|z|\ge c_0\sqrt N$ and $D=|\beta z|/\sqrt N$,
$$
 \boxed{ N^{-1/2}|K(z)|\ll_{\eta} N^{u_k}D^{b_k+\eta}}
             \qquad(\eta>0).                                      \tag{2}
$$
For bounded $D$ in this range use (4) of the sixth-moment proof. Otherwise, conjugate if necessary so $\beta z>0$. In its Poisson formula change variables by $u=v^2$, putting $g(v)=2v|W(v^2)|^2$ for $v>0$ and zero elsewhere. We get
$$
     K(z)=N\sum_{\ell\in\mathbb Z}\int g(v)e(N(Dv-\ell v^2))\,dv .
$$
The terms outside a fixed positive range $cD\le\ell\le CD$ have total $O(1)$ by repeated integration by parts, since the phase derivative there is $\gg N(D+|\ell|)$. For the remaining terms complete the square. Uniformly in $a$, one has for $B\ge1$
$$
 \int g(v)e(-B(v-a)^2)\,dv
   =\frac{e(-1/8)}{\sqrt{2B}}\left(g(a)+O_g(B^{-1})\right).
$$
Indeed apply Fourier inversion to $g$ and the Gaussian integral, first with a positive damping factor tending to zero. After removing the displayed prefactor the Fourier multiplier is $e(\xi^2/(4B))$. Its difference from 1 costs $O(B^{-1}\int|\widehat g(\xi)|\xi^2d\xi)$, proving uniformity.

Thus $K/\sqrt N$ equals, up to $O(N^{-1}D^{-1/2}+N^{-1/2})$,
$$
 \frac{e(-1/8)}{\sqrt{2D}}
   \sum_{\ell\asymp D} \left(\frac{D}{\ell}\right)^{1/2}
      g\left(\frac{D}{2\ell}\right)e\left(\frac{ND^2}{4\ell}\right).
$$
The amplitude is bounded with bounded total variation. Apply [Heath-Brown, Theorem 3 with (5)–(6)](https://arxiv.org/pdf/1601.04493#page=4) on a bounded number of dyadic subintervals, using partial summation. In the theorem's notation the length parameter is comparable to $D$ and the phase parameter to $ND$. The $j$-th derivative has magnitude $j!ND^2/(4\ell^{j+1})\asymp_j ND^{1-j}$ for every $j\ge3$. The phase parameter may be multiplied by a fixed constant to dominate the length parameter. Hence the unweighted interval sums are $O_\eta(N^{u_k}D^{1/2+b_k+\eta})$. This proves (2).

## Large values at one width

Let $\mathcal N(V)$ count $Z_h(y)\ge V$ at a single width, $V\ge1$. For either $k=8,9$, set
$$
 B_k=u_k/b_k,\qquad A_k=2+(2+2u_k)/b_k .
$$
Then
$$
 \boxed{\displaystyle
 \mathcal N(V)\ll_\epsilon R^\epsilon
       \left(\frac{R^{1/2}}{V^3}+\frac{R^{1+B_k}}{V^{A_k}}\right).}   \tag{3}
$$

Work first with $S(t)$ at $1/\sqrt N$-scale separated points in an interval of length $O(R)$. For a threshold $U$ partition that interval into pieces of length
$$
     D_*=\sqrt N\,\left(\frac{c U^2}{N^{u_k}R^{2\eta}}\right)^{1/b_k}
$$
with $c>0$ sufficiently small. Within one piece use (2) for the far pairs. The extra $D^\eta$ is $O_\eta(R^\eta)$ since all differences are $O(R)$. Thus their total contribution to the Gram inequality is at most half the left side. When $D_*<c_0\sqrt N$ there are no such pairs. Near pairs cost $O(m\sqrt N)$ for $m$ values as in [the original proof](MOMENTS.md). This yields
$$
 \#\{t:|S(t)|\ge U\}
    \ll_\eta \sqrt N\,U^{-2}
       + R^{1+2\eta/b_k} N^{B_k} U^{-2-2/b_k}.                      \tag{4}
$$
For $h\ge R/\sqrt N$ split the three arguments as before. For $h<R/\sqrt N$, the derivative selection replaces $U$ by a constant times $gU$ with $g=R/(h\sqrt N)>1$ and costs $O(g)$ lists. Both terms in (4) decrease by at least $g^2$ before paying that cost. These statements follow directly from [the sampling argument](MOMENTS.md#sampling-at-either-side-of-the-natural-width).

The height-dependent truncation and band selection in (5)–(7) there give $N\le R X^\tau/V^2$ and $U\gg V X^{-\eta}/\log X$. Substitute in (4) and sum over the logarithmically many bands. Choosing $\tau$ arbitrarily small and then $\eta$ sufficiently small compared with $\tau$ absorbs all losses into $R^\epsilon$. This proves (3).

## Why the allowance is enough

For the listed counts, [Huxley's circle and divisor bounds](https://doi.org/10.1112/S0024611503014485) give
$$
     Z_h(y)\ll_\epsilon R^{131/208-1/2+\epsilon}
                        = R^{27/208+\epsilon}.
$$
Indeed the main terms have bounded second differences here, and fixed dilations of the errors obey the same bounds. Thus for $6\le p\le 6.284$, the first term of (3) contributes at most $R^{1/2+(27/208)(p-3)+\epsilon}\ll R$ to each dyadic height band after reducing $\epsilon$. The pointwise input is needed in this step. The [coefficient counterexample](MOMENTS.md#a-limitation-of-using-coefficient-sizes-alone) explains why an arbitrary coefficient list does not suffice.

For the remaining term the two lines have coefficients

| $k$ | $A_k$ | $B_k$ |
|---|---:|---:|
| 8 | $1914/301$ | $8/903$ |
| 9 | $4661/742$ | $9/1484$ |

Put $s=\log V/\log R$. The exponent in excess of 1 in the height band's contribution to the $p$-th moment is at most
$$
        \min_{k=8,9}\big\{ B_k+(p-A_k)s \big\}+\epsilon .
$$
For $A_9<p<A_8$ the lines have opposite slopes. Their intersection is at $s=5/138$, where $A_k-(138/5)B_k=214/35$. This gives the maximum $5(p-214/35)/138$. Since $R=X^{1/2}$ the loss on $X$ is half that. The logarithms from summing over widths and heights can again be absorbed into an arbitrarily small epsilon. For $Z_h<1$ use the second moment as in [the sixth-moment proof](MOMENTS.md). This proves (1). The same calculation works a little above $2\pi$, and smaller $p\ge2$ follow by comparison on $Z_h\ge1$.

**FINITE-EXACT comparison.** The [checker](turn_exponent.py) uses the [certified Jacobi interval](../cassidy_tournament_20261229/angle.out) and an independent alternating-series enclosure for $\pi$. The [output](turn_exponent.out) gives $0.00000108521640<\delta-\delta_*<0.00000108521641$. Thus even $\epsilon=10^{-6}$ in (1) works. This use of $\delta$ is a sufficient allowance for the moment estimate. It supplies no bound for unbounded orders.
