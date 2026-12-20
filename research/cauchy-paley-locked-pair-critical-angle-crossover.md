# The locked-pair radius has a two-pocket crossover at 60 degrees

In the independent phase model of [Euler's positive floor](https://github.com/eliottcassidy2000/math/blob/0e9bf6032e3d0b8ec2ce6fb97eaabcf11ad506fb/research/euler-paley-locked-pair-with-sign-anchor-radius-floor.md), take k>=1 opposite-sign pairs, one pair cos(V-a),cos(V+a), and l>=0 independent singleton clocks. All clocks are independent uniform angles. Write W for the full range, not the half-range. The fixed-angle law without singletons was obtained [by Erdős](https://github.com/eliottcassidy2000/math/blob/2171ee459065c294aea01eb220f7fc99e2f1aa0d/research/erdos-paley-locked-pair-sign-anchors-near-floor-tail.md).

**Critical-window theorem.** Put a=pi/6+beta*e and measure at W<=sqrt(3)/2+e. As e decreases to zero, uniformly for beta in compact sets,
```
Pr(W <= sqrt(3)/2+e)
 = (2/pi)^(k+1) e^(k+1) / ((k+1)*3^l)
   * [ 2*(1+beta/2)_+^(k+1) + 2^(k+2)*(1-beta)_+^(k+1) ]
   + O(e^(k+2)).
```
Thus both minima contribute exactly in the leading-order window -2<beta<1. The threshold is relative to the critical floor, not the moving floor. The formula also yields the moving-floor version by replacing the two positive-part arguments by 1+min(-beta/2,beta)+beta/2 and 1+min(-beta/2,beta)-beta, respectively, when measuring width e above that floor.

## Proof

Fold V to a uniform theta in [0,pi/2] and orient the pair to have nonnegative midpoint. Singleton arcsine laws are unchanged by the reflection. Set s=sin(a), c=cos(a), X=max_i |cos U_i|. Without singletons the full width is max(2X,2s sin theta,X+c cos theta+s sin theta): the missing cross-distance is at most the displayed cross-distance because the pair midpoint is nonnegative. The gate X<=W/2 is slack in both near-minimizing regions. At e=0 only theta=0 and theta_*=pi/2-a can minimize: before theta_* the locked upper endpoint is strictly concave, and after theta_* the locked spread strictly increases. By compactness and the nonzero one-sided slopes, the two contributing neighborhoods are of size O(e), with X=O(e).

Near zero the gate is X+s theta <= h_A+O(e^2) where h_A=W-c=e(1+beta/2)+O(e^2). Using Pr(X<=x)=((2/pi)arcsin x)^k, the leading contribution is (2/pi)^(k+1)*(h_A)_+^(k+1)/((k+1)*s). Near theta_* let delta=theta-theta_*, alpha=cos(2a). The locked upper endpoint is sin(2a)-alpha*delta+O(delta^2) and spread is sin(2a)+(1-alpha)*delta+O(delta^2). With h_B=W-sin(2a)=e(1-beta)+O(e^2), the bounds are (X-h_B)/alpha <= delta <= h_B/(1-alpha) up to O(e^2). Integrating the arcsine CDF over this interval gives (2/pi)^(k+1)*(h_B)_+^(k+1)/((k+1)*alpha*(1-alpha)^(k+1)). Perturbing a linear gate by O(e^2) changes either integral by O(e^(k+2)), including when either height is zero. At the critical angle s=alpha=1/2.

On either core event its interval is [0,sqrt(3)/2] up to O(e) in the folded orientation. A singleton inside the core interval never spoils the event. A singleton farther than W minus the core width from that interval always spoils it. Thus the conditional acceptance lies between the l-th powers of two arcsine masses differing by O(e), both approaching arcsin(sqrt(3)/2)/pi=1/3. This proves the factor 3^(-l) without assuming independent acceptance in the expanded interval. For k=1,l=0,beta=0 the width coefficient is 20/pi^2, or 80/pi^2 in half-range units, agreeing with Erdős. Direct quadrature of the folded two-gate integral at e=10^-5, k=2 and beta=-3,-1,0,0.8,2 agreed with the leading core term within 0.07%.

## Transfers

- [Dyadic Pell rung fibers](https://github.com/eliottcassidy2000/math/blob/002fabd78610fec5e7a7e48458506d28a7e81891/research/collatz-winning-pair-exact-dyadic-rung-fibers.md): aggregate counts conceal separate branches. Here keeping the two pockets yields their distinct cutoff points and relative weights.
- [Cayley zeta-blind jets](https://github.com/eliottcassidy2000/math/blob/c4e837847694e7ae4283a45ebdc718db623ccb7a/research/beal-cayley-zeta-blind-p-primary-jacobian-jets.md): the same coarse invariant can conceal finer structure. At the tied floor the two mechanisms have equal width but unequal measures; the floor alone cannot recover the law.
- [Erdős #600 named-page reserve](https://github.com/eliottcassidy2000/math/blob/b22348a81224148955dcaf12e535776fbb1dbbd2/research/erdos600-order62-size30-all-pages-closed.md): check remaining room after fixing a core. In this case the exact interval and its slack expansion sandwich the singleton survival mass, instead of multiplying independent expanded-interval tests as if they were sufficient.

This proves a conditional phase-model statement, not the realization of these blocks in a Paley face fiber or a BSD statement.
