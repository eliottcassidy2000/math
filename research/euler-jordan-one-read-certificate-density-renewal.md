# Marked one-read Jordan pressure and fixed-mass certificate density

Extend Hadamard's unweighted b=1 renewal pressure (19dad06c649f93f8b7a480e4e8d25fae4dd1fd0e). Let a(n,d) count partitions with an actual optimal one-read bank of size d. Set y>0, t=exp(-x), E=t+y*t^2/(1-t), I=y*t/(1-t), and

    R_y(z)=E z + [E^2+(2y-1)t^2] z^2 + E^2 I z^3/(1-I z),
    G_y(z)=y z/(1-z)^2.

Define lambda_y(x) as the reciprocal of the unique positive root R_y(z)G_y(z)=1 below min(1,1/I), and B(y)=integral_0^infinity log lambda_y(x) dx. Then

    log sum_d a(n,d)y^d ~ 2 sqrt(B(y)n).

Under uniform sampling of fixed-mass marked banks,

    d/sqrt(n) -> B'(1)/sqrt(B(1)) approximately 0.79779

in probability, with exponential-in-sqrt(n) concentration outside every fixed neighborhood of that limit.

## Proof

Hadamard's exact run transfer (20363885cad3b1b99bafdc1aff972ba85c765144) gives the displayed one-site, two-site and longer-run weights. The two-site weight expands as 2y t^2+2y t^3/(1-t)+y^2 t^4/(1-t)^2 so is positive for every y>0. A gap of length j has y*j marked weight. Positive consecutive renewal lengths 2,3 force a unique simple dominant pole. On any compact positive y interval the run weights are monotone in t and the cut comparison of the unweighted proof remains valid: at most one endpoint/special-run tag and one physical marked gap are lost per cut, each bounded by a fixed constant times the old gap size. Joining with a blank guard loses at most a fixed constant per cut. The head and tail estimates become product(C_y(1+u_k)) and a polynomial factor times product(1+C_y e^(-epsilon*k/2)), respectively, since at most one mark per occupied site or gap must be paid. Thus epsilon log Z(exp(-epsilon),y) -> B(y) by freezing the interior into finite blocks and then shrinking the head and tail. The same lower construction requiring repeated size one yields this pressure; adding another size-one part preserves all actual banks and their y-weights. The monotone-padding coefficient argument in Hadamard's note therefore applies to the weighted coefficients for every fixed y.

Put F(u)=B(exp(u)). The frozen pressure is analytic in u by the simple pole equation. Each finite frozen block of N sites has certificate size at most N, so its normalized log partition has derivative bounded by one and is convex; the limit inherits Lipschitz continuity and convexity. For x>=1, convexity bounds the magnitude of the derivative between two slightly wider u endpoints by O(exp(-x/2)), using the uniform tail pressure bound there. On x<1 use one. Dominated convergence gives differentiability of F. The fixed-mass weighted exponential formula is the limiting log-MGF at speed sqrt(n), namely 2(sqrt(F(u))-sqrt(F(0))). Its derivative at zero is F'(0)/sqrt(F(0)); exponential Markov with small fixed positive and negative u gives the stated two tail bounds.

## Numerical illustration

Bisection for the pole and midpoint integration at x=v^2, 16000 points on v in [0,sqrt(50)], gives F(-.01),F(-.005),F(0),F(.005),F(.01) approximately 2.536890979,2.543240400,2.549603102,2.555979101,2.562368414. Central difference gives F'(0)~1.27387006 and density 0.79779047. The integral, not the decimal, defines the constant.

## Archive transfers

- [Unbounded Pell marks at frozen first hits](https://github.com/eliottcassidy2000/math/commit/8c90de52ccb380c3c1d7a279c1492b0d02230693) distinguishes the marked count from total renewal mass; here fugacity persists before and after freezing.
- [Frozen-apex cactus coloring transfer](https://github.com/eliottcassidy2000/math/commit/da631ad996494f3f702a80f536f899181609e8e7) preserves local compatibility rather than an aggregated count; the two run endpoints and gap register play that role here.
- [Odd-group minimax tilted moment](https://github.com/eliottcassidy2000/math/commit/e2082e7eb73986c4e816f853bfbbd62763056cd4) uses tilt to locate a target statistic; here it gives an actual typical certificate, not an extremal minimax claim.

No central-limit prefactor or unmarked A000568 asymptotic is claimed.
