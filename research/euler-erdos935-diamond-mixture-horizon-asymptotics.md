# The diamond's macroscopic mixture weight has two exact horizon asymptotics

Let C_Z be the macroscopic coefficient in the [nine-probe supercritical mixture](https://github.com/eliottcassidy2000/math/blob/41f17f3e67a792864a9c6831597238b39044b87a/research/erdos935-diamond-supercritical-log-mixture.md). The available surplus horizon gives two different limits:
    
    C_Z → log(2)/25920                     as Z→0,
    C_Z ∼ Z²/1049760                       as Z→∞.

These are iterated limits: first take the stated activation asymptotics at fixed Z, then vary Z. In the first limit the normalized endpoint surpluses have an independent radial and split law; in the second they approach a uniform triangle. No interchange with a simultaneous b,Z limit is assumed.

## Keep original surplus coordinates

Write x=1−exp(−a), y=1−exp(−d), and R=2(1−exp(−Z/2)). In the displayed integral for C_Z, the two original-coordinate Jacobian factors cancel dx dy. Thus C_Z equals 1/(720 R⁶) times the integral on a,d≥0, a+d≤Z of

    F(x,y)=(x+y)^6 /
      [(1+2x)(2+x)(1+2y)(2+y)(x+2y)(2x+y)].

At x=y=0 extend by zero: the last two factors are each bounded below by x+y, so F is bounded and continuous on the closed unit square. Scale a=Zv and d=Zw to the unit triangle.

For small Z, x/Z→v and y/Z→w uniformly. The center factors scale as Z², while the four boundary factors tend to the product 4. After dividing F by Z⁴, it is dominated by a constant times (v+w)^4, using that x is comparable to Zv uniformly for Z≤1. Since R/Z→1 and da dd=Z² dv dw, the limiting integral has density proportional to

    (v+w)^6 / [(v+2w)(2v+w)].

Set t=v+w, u=v/t. The Jacobian is t, so the product density separates as t⁵/[(2−u)(1+u)] on (0,1)². Its integrals are 1/6 and (2/3)log 2. The remaining prefactor is 1/(4·720), yielding log(2)/25920. Thus the normalized total t is Beta(6,1), and independently the split ratio has the same nonuniform density as the logarithmic diamond. This agreement of split law follows from the two center loads, not from assuming unjoined endpoints are exchangeable with all interior sites.

For large Z, x,y→1 at every interior scaled point. Bounded convergence gives F→64/729 and R→2. The area of the unit triangle is 1/2, yielding 1/(720·729·2). Under the macroscopic component, the rescaled original endpoint pair (a/Z,d/Z) therefore converges to the uniform unit triangle. In particular the limiting total is Beta(2,1), and the split is independently uniform, in contrast with the small-surplus law.

This evaluates the coefficient and coordinates of the fully spaced pulse-model mixture. It does not control exceptional prime starts or resolve Erdős #935.
