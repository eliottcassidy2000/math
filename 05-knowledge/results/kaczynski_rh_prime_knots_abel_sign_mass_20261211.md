# Barrier-pole sign mass survives natural prime weighting

Euler's equal-sign Abel-mass obstruction transfers to prime knots with their **ordinary logarithmic weights**, not just to a specially chosen mesh. It also preserves each complex pole residue on a gap-weighted clock. The argument applies to the real zeta phase packets already used in the seminar; we state it for the Möbius–Bernoulli packet F of the preceding note.

Let B=1-sup Re rho and suppose a zero rho=1-B+i gamma lies on the barrier. Write U(x)=e^(Bx) F(e^x). Let c be the leading coefficient of the order-m pole of its one-sided Laplace transform A(z)=integral_0^infty e^(-zx)U(x)dx at z=i gamma. Then for either sign,
```
liminf_(delta down to 0) delta^m sum_p (log p)/p * p^-delta
                              * [p^B F(p)]_± >= |c|/2.
```
In fact each of these prime sums is asymptotic to its corresponding positive continuous Abel integral, separately, even if that integral grows faster than delta^-m. No size condition on the other pole coefficients is needed.

## Exact transfer by gap weights

Let x_j be any increasing clock with Delta_j=x_(j+1)-x_j=O(e^-eta x_j), some eta>0; log primes and fixed power clocks are examples. From the pole-free Mellin contour below B, |U|+|U'|=O_epsilon(e^(epsilon x)) for every epsilon>0. In the case B=0 the unconditional log-size and first derivative suffice. For every 0<delta<=1 and every fixed omega, the error between the continuous Laplace pairing at delta+i omega and
```
sum_j Delta_j e^(-(delta+i omega)x_j) U(x_j)
```
is uniformly O_omega(1), by differentiating within cells and summing Delta_j² e^(epsilon x_j) with epsilon<eta. The same comparison holds for each positive part at real delta, by the Lipschitz property of max(x,0). At omega=gamma this gives the exact leading coefficient c after multiplication by delta^m. At omega=0 the continuous signed transform is O(1): its meromorphic continuation has no real pole at the barrier. Thus the absolute mass is at least |c| delta^-m to leading order, and each sign gets at least half. Other ordinates need not be isolated on the real axis.

## Natural prime weights without a power-saving PNT error

Partition physical intervals into [Y,Y+Y^(1-eta)] with, for example, eta=1/5. The [Guth–Maynard uniform short-interval PNT](https://annals.math.princeton.edu/2026/203-2/p06) gives sum log p/p=(1+o(1)) times the log length of each cell, uniformly as the left endpoint tends to infinity. The prime-power contribution is negligible here. On a cell both positive functions e^-delta x U_±(x) have variation bounded by O(e^(epsilon x)) times its log length. Thus replacing either by a cell value produces a globally summable *additive* error for the integral and prime sum. The 1+o(1) discrepancy in the cell prime mass is used only on the nonnegative cell values: it is a *relative* comparison, not multiplied by an unbounded signed oscillatory profile. For any fixed tolerance the relative error beyond a large cell is smaller than the tolerance; the finite initial part is O(1). Since the continuous positive and negative masses each diverge by the pole, their prime sums are asymptotic to them separately. This proves the natural-weight consequence.

## A finite harmonic improvement

Suppose additionally that the pole at i gamma has no order-m or higher companion at i times 3 gamma. Align the phase of the fundamental by an angle theta_0. The trigonometric test
```
T(theta)=(2/sqrt(3)) [cos theta-(1/6) cos 3theta]
```
has supremum one (put x=cos theta and maximize the cubic on [-1,1]). Its fundamental contributes (2/sqrt(3))|c|, while the third harmonic vanishes after multiplication by delta^m. The preceding bounded gap-clock transfers apply at both harmonics. Consequently each positive mass lower coefficient improves from |c|/2 to |c|/sqrt(3), including for natural prime weights.

If every higher odd multiple has pole order less than m (or is regular), take Fejer means of sign(cos theta) instead. They are bounded by one, involve only finitely many odd harmonics at each stage, and their fundamental cosine coefficient tends to 4/pi. Taking the Abel limit first proves the lower coefficient 2|c|/pi on each side. These additional nonresonance conditions are explicit; no claim is made that they always hold for zeta zeros. One can equally replace the polynomial test by any bounded finite trigonometric test and retain the leading coefficients of its actual resonances.

Archive prompts: Abel–Dini figurate mass ordering (d50466cf), the prime-cell moment filter (90504616), and arbitrary-order positive clock quadrature (85e9a7ea). They suggested separating absolute mass from the signed residue before moving from one clock to another.
