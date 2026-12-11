# What the quarter-power quantile fluctuation measures

For the actual fixed prime clock let $c=\varphi(q)$, $U(t)=c\mu(t)$, $F(t)=(t-U(t))/c$, and $R(a)=\inf\{t:U(t)\ge a\}$. Define the excess density of the full late bill charged to deadlines over the bill accruing in physical time by
$$
 h(a)=\frac{(R(a)-a)_+}{c}-F(a)_+ .
$$
The fixed-clock comparison bounds the total variation of $h(a)\,da$ on a dyadic band by $O_{q,d}(Z^{5/4}\log^2(2Z))$. Two results distinguish cancellation in time from the cost of a selector allowed to track every fluctuation. [Fixed-clock quantile comparison](DEADLINE-QUANTILES.md) · [Spectral input and arithmetic scope](SPECTRAL-AREA.md)

**PROVED with the same critical-line input for the prime clock.** Its primitive $B(x)=\int_0^x h(a)\,da$ is nonnegative. For $Z\ge2$,
$$
 \int_Z^{2Z}\left| B(x)-\frac c2F(x)_+^2\right|dx
       \ll_{q,d} Z^{7/4}\log^4(2Z).
$$
For every fixed $C^1$ weight $w$ compactly supported in $(1,2)$, the signed substitution of deadline for accrual density has the second-order profile
$$
 \frac1Z\int_Z^{2Z} w(a/Z)h(a)\,da
  =-\frac c2\int_1^2 w'(u)u\,G(\log Z+\log u)_+^2\,du
   +O_{q,d,w}\bigl(Z^{-1/4}\log^4(2Z)\bigr).
$$
Here $G$ is the actual fixed-clock log-scale zero sum. The right-hand integral is a Bohr almost-periodic function of $\log Z$. Thus a smooth selector sees a signed correction of order at most $Z$ with an explicit profile, one scale below the leading $Z^{3/2}$ bill. The receipt-booked cumulative bill falls short of accrual by exactly $cF(x)_+^2/2$. Due-booking and receipt-booking therefore give opposite second-order corrections under these weights.

**PROVED for a single constructed clock.** There is an integer-date clock of slope one with receipts of either zero or two at every positive integer, for which on **every** sufficiently large dyadic band
$$
 \int_Z^{2Z}|(R(a)-a)_+-F(a)_+|\,da
 \ \asymp\ \int_Z^{2Z}|R(a)-a-F(a)|\,da
 \ \asymp\ Z^{5/4}.
$$
It has $F(t)=\sqrt t\,G_*(\log t)+O(1)$, with a fixed mean-zero continuous periodic $G_*$. Every nonzero Fourier coefficient has exactly the form $\pm(1/2+i\gamma)^{-1}$ at its own frequency, and there are $O(1)$ frequencies per unit interval. There are both early and late phases. Hence monotone arrivals, critical-line coefficient bounds and a uniform explicit-formula remainder permit the exponent $5/4$ even in the positive late-bill comparison. Whether an actual fixed prime clock attains this power remains **OPEN**. The constructed spectral locations and signs come from a Fourier series, and the receipts are supported on integer dates.

## The future cost of today's unpaid mass

A deadline $a\le x$ contributes its bill after time $x$ exactly at times $t\ge x$ with $U(t)<a$. Slicing by $t$ gives
$$
 B(x)=\frac1c\int_x^\infty (x-U(t))_+\,dt
     =\int_0^\infty \big(F(x+s)-s/c\big)_+\,ds .
$$
Freezing $F$ at the cut gives the triangle $cF(x)_+^2/2$. We bound the error of this single substitution in averaged absolute value.

The fixed-clock bound $\sup_{[Z/2,4Z]} |F|\ll\sqrt Z\log^2(2Z)$ also follows directly from the stretched-exponential time tail in the spectral note. At a positive value $v$ the preceding interval of length $\min(cv/2,Z/4)$ retains at least $v/2$ by monotonicity of $U$. For a negative value take the following interval. Apply the time tail on a bounded number of neighboring dyadic bands. For $x\in[Z,2Z]$ both positive-part integrals thus truncate at $M=C_{q,d}\sqrt Z\log^2(2Z)$, for sufficiently large $Z$ with $M<Z$. Indeed $U(x+M)\ge x$ and $U$ is nondecreasing.

For $1\le s\le M$ the spectral height truncation at $T=Z/s$ gives
$$
 \int_Z^{2Z}|F(x+s)-F(x)|\,dx\ll_{q,d} Z(1+\sqrt s)\log(2Z).
$$
The two tails cost $O(Z^{3/2}\log(2T)/\sqrt T+Z\log(2Z))$ in local $L^1$. The integrated derivative of the height-$T$ polynomial on the enlarged band is $O(\sqrt{ZT}\log(2T))$, so its translate costs at most $s$ times that quantity. For $s<1$ use $T=Z$ instead. The positive part is 1-Lipschitz, hence the integrated triangle error is $O(Z\log(2Z)(M+M^{3/2}))$, as claimed.

Integration by parts against $w(a/Z)$ removes the primitive's boundary terms. The almost-everywhere explicit formula $F(t)=\sqrt t\,G(\log t)+O_{q,d}(\log(2t))$ and its local square bound allow replacement of $F_+^2$ by $tG_+^2$ in the normalized result, at cost $O(Z^{-1/2}\log(2Z))$. Finite-frequency approximations to $G$ converge in the uniform local $L^2$ norm. Their positive squares therefore converge in uniform local $L^1$, which proves almost periodicity after integration. For a single interval selector the same exact primitive gives the uniform bound $|\int_I h|\ll_{q,d} Z\log^4(2Z)$ for all $I\subseteq[Z,2Z]$.

## A fixed critical-line spectrum with a sharp translation modulus

Let $0<L<1$ be small, with its value fixed below. On the unit circle $\mathbb R/\mathbb Z$ define the real Fourier series
$$
 g_L(s)=2\Re\sum_{n\ge1}
        \frac{\varepsilon_n}{L/2+2\pi i n}\,e^{2\pi i n s}.
$$
On each dyadic block $N\le n<2N$, $N=2^j$, take the signs of the length-$N$ Rudin–Shapiro polynomial $P_j$ in order. The recursion $P_{j+1}=P_j+z^{2^j}Q_j$, $Q_{j+1}=P_j-z^{2^j}Q_j$, $P_0=Q_0=1$, gives $|P_j|^2+|Q_j|^2=2N$ on the circle. Every prefix of either polynomial splits recursively into at most one complete signed block of each smaller size, up to a monomial shift. Thus *every prefix* is $O(\sqrt N)$ in supremum norm by a geometric sum. [Benedetto and Sugar Moore, Definition 1.1 and Remark 1.4](https://www.math.umd.edu/~jjb/benedetto_sugar-moore_2009.pdf#page=3)

By summation by parts the weighted block has supremum norm $O(N^{-1/2})$. Its derivative is $O(\sqrt N)$ by the same summation, since $n/(L/2+2\pi i n)$ has bounded size and bounded total variation on the block. The constants are uniform in $L\le1$. Sum the bounds $\min(N^{-1/2},|h|\sqrt N)$ over the dyadic blocks to obtain uniform convergence, boundedness, and the global modulus $\|g_L(\cdot+h)-g_L\|_\infty\le C\sqrt{|h|}$.

The mean-square increment even has the Brownian bridge coefficient. Give the starting phase $s$ uniform measure on $[0,1]$. Parseval and the Fourier coefficients of $\mathbf 1_{[0,h]}-h$ give, for $0<h<1$,
$$
 0\le h(1-h)-\|g_L(\cdot+h)-g_L\|_2^2 \le C L^2h^2.
$$
Indeed replacing $|L/2+2\pi i n|^{-2}$ in the increment sum by $|2\pi n|^{-2}$ yields exactly the squared norm of that centered indicator. The change costs $O(L^2\sum_{n\ne0}|e^{2\pi i n h}-1|^2/n^4)=O(L^2h^2)$. Thus dividing the mean-square increment by its supremum bound gives, for all sufficiently small $h>0$,
$$
            \int_0^1|g_L(s+h)-g_L(s)|\,ds\ge c_0\sqrt h ,
$$
where $c_0>0$ is independent of $L$.

## Monotone receipts and the clock's own inverse shift

Take $L_0=1/8$, $\gamma_0=2\pi/L_0$, and use the single low mode
$$
 b(y)=2\Re\frac{e^{i\gamma_0 y}}{1/2+i\gamma_0},\qquad b_*=\max b>0.
$$
Choose $L=L_0/K$ with a sufficiently large integer $K\ge2$. Set
$$
 G_*(y)=b(y)+L g_L(y/L),\qquad f(t)=\sqrt t\,G_*(\log t).
$$
The combined spectrum is periodic with period $L_0$, has zero mean, and its two low frequencies are disjoint from the high harmonics. The factor $L$ gives exactly the claimed residue at every high ordinate $\gamma=2\pi n/L$.

For $t\asymp Z$ and $|\delta|\le Z/2$ with $t+\delta\asymp Z$, the smooth low mode and the square-root modulus of the high part give
$$
 |f(t+\delta)-f(t)|\ll |\delta|/\sqrt Z+\sqrt{L|\delta|}.
$$
All constants are uniform for small $L$. In particular $n-f(n)$ is eventually strictly increasing on integer dates, with each step between $1/2$ and $3/2$. Define $U(t)$ there by $2\lfloor(\lfloor t\rfloor-f(\lfloor t\rfloor))/2\rfloor$. This is nondecreasing with jumps zero or two. A finite initial segment of zero-or-two receipts can be chosen to reach its starting value since that value is an even integer in $[0,2n]$ at all sufficiently large $n$. The modulus on intervals of length one then gives $F(t)=t-U(t)=f(t)+O(1)$.

Write $\Delta=R(a)-a$. The bounded overshoot at a receipt implies $\Delta=f(a+\Delta)+O(1)$. Since $|f(t)|\ll\sqrt t$, inversion gives $|\Delta|\ll\sqrt a$. Applying the modulus first on this scale gives $\Delta=f(a)+O(a^{1/4})$, then applying it to the remaining change of argument gives, uniformly on a dyadic band,
$$
 R(a)-a-F(a)=f(a+f(a))-f(a)+O(Z^{1/8}+1).
$$
The first modulus bound already proves the $O(Z^{5/4})$ upper estimate.

Every sufficiently large log band $[\log Z,\log(2Z)]$ contains $[y_*,y_*+L]$ starting at a maximum of $b$. Here $Y=e^{y_*}\asymp Z$, and $a$ ranges from $Y$ to $Ye^L$. The initial debt and inverse displacement are both positive on this interval. Write $s=\log a/L$, $h_0=b_*/(L\sqrt Y)$ and
$$
 \theta(a)=L^{-1}\log(1+f(a)/a).
$$
Uniformly there, $\theta(a)/h_0=1+O(L+Y^{-1/2})$. This follows from $\sqrt{Y/a}=1+O(L)$, $G_*(\log a)=b_*+O(L)$, and the logarithm expansion, with absolute constants allowed to depend on the fixed low mode. The smooth parts of $f(a+f(a))-f(a)$ contribute $O(1)$. Its high-frequency contribution is
$$
          L\sqrt a\,\{g_L(s+\theta(a))-g_L(s)\}+O(1).
$$
As $s$ traverses a full unit period, the average absolute increment with fixed shift $h_0$ is at least $c_0\sqrt{h_0}$. Replacing $h_0$ by $\theta(a)$ costs at most $C\sqrt{h_0}\sqrt{O(L+Y^{-1/2})}$ pointwise. Choose $K$ once to make this loss below half the lower bound for all large $Y$. Since $da=L a\,ds$, the subinterval alone gives a lower bound $\gg_L Z^{5/4}$ after integrating. The inverse-approximation error integrates to $O(Z^{9/8})$. Positivity throughout the chosen subinterval gives the same lower bound for the positive late-bill density difference. On the remaining band, the positive-part difference is bounded by the signed absolute difference. This proves both comparisons.
