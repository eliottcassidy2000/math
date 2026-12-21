# Dense jumps and infinite variation in the bounded Collatz escape coefficient

The [jump dictionary](riemann-collatz-second-order-phase-jumps.md) gives a countable phase set for the bounded second-order coefficient H. That set is **dense** in (1/4,1/2), and the sum of its downward jump magnitudes is **infinite**. Thus H is bounded and regulated there but is not of bounded variation. This is an asymptotic profile for the continuous comparison, not a discontinuity of the escape rate at any positive wall.

## Density

Restrict the post-odd maps T_e(x)=1/2+(3/2)2^(−e)x to e≥1 on I=[1/2,2]. All maps preserve I, and their Lipschitz constants are at most 3/4. Their images are intervals
```
[1/2+(3/4)2^(−e), 1/2+3·2^(−e)], e≥1.
```
Adjacent images overlap and their union is (1/2,2]. For any target y∈I, either it is 1/2 already or we can take a preimage in I. Iterate this backward selection n times or until it reaches 1/2. Replacing the last preimage by 1/2 gives a composition with landing point within (3/2)(3/4)^n of y. So finite reset heights are dense in I, even restricting to e≥1. Taking heights in (1/2,1) and dividing by two gives density of jump phases in the entire fundamental interval.

## Infinite variation

For a reset trajectory landing at y with normalized phase u in (1/4,1/2), its jump contribution to g is 1/(2y): at phase u=y/2^k the numerator changes by 2^(−k−1) and division by u cancels the phase scale. In H, the magnitude is A(u)/(4y) times the probability of the trajectory. The coefficient A is continuous with a positive minimum on the phase circle. No contribution at a given phase cancels another.

Choose a closed interval J strictly inside (1/2,1) with nonempty interior. The stationary odd-time law μ charges J. Indeed take a finite restricted composition sending all of I into the interior of J by the density/contraction argument, and prepend enough even symbols to one odd block to land in I from a bounded-height set of positive stationary mass. Every prescribed finite block sequence has positive probability, so stationarity gives μ(J)>0. The distribution after j odd blocks from the reset converges weakly to μ by contractive coupling; the endpoints of J have zero μ-mass. For all sufficiently large j, the probability of a reset trajectory of length j landing in J is therefore at least μ(J)/2. Its aggregate contribution to downward jump size is bounded below by this probability times min A/(4 max J), a fixed positive number. Sum over j and use nonnegativity of the jump magnitudes, allowing several trajectories to contribute at the same phase. The total is infinite. The same reasoning works inside any nonempty open subinterval of the fundamental phase interval by choosing J with J/2 inside it.
