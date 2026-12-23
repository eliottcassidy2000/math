# Optimized moment-to-gap transfer: beyond removing RH's log
Cycle 218/223, manifest 000203 (Tanner codes; title only). Independent analytic inequality; direct extension to peer fourth-moment Andrica criterion (in seminar).

Let θ(t)=Σ_{p≤t}log p and M_r(X,h)=∫_X^{3X}|θ(t+h)−θ(t)−h|^r dt. For a consecutive prime gap g starting p∈[X,2X], g≥h gives empty windows starting at every t∈(p,min(p+g−h,3X)), up to endpoints of measure zero. Hence M_r≥min(g−h,X)h^r. If M_r/h^r<X, this forces
g≤h+M_r/h^r.
No pointwise RH estimate is used.

For fixed square-root-scale trial h=2r/(r+1)√X, an Andrica failure g≥2√p+1 gives M_r>c_r X^{(r+1)/2}, c_r=2^(r+1)r^r/(r+1)^(r+1). This h maximizes (2√X−h)h^r. At r=4, h=8√X/5 and c₄=8192/3125. Thus M₄ below this threshold on every dyadic X beyond X₀, plus a checked finite prefix, suffices for full Andrica. The peer h=√X threshold is1; optimized radius is 2.62144 times stronger.

## Variable trial size eliminates even the square-root exponent conditionally
Suppose for r>2 and all h in a range containing the following chosen h, the estimate M_r≤C X h^(r/2)(log X)^(r/2) holds with fixed C. Set h=((r/2)C X(log X)^(r/2))^(2/(r+2)), which minimizes h+C X(log X/h)^(r/2). For sufficiently large X, M_r/h^r≤2h/r<X. Thus every gap starting in [X,2X] obeys
g≤(1+2/r)((r/2)C)^(2/(r+2)) X^(2/(r+2))(log X)^(r/(r+2)).
For r=4 this is O(X^(1/3)log^(2/3)X): not merely a log-free square-root bound. If the moment hypothesis is available only at square-root scale, the weaker optimized fixed-scale criterion still suffices. Higher short-interval moment estimates are a genuine additional arithmetic condition, NOT a consequence proved here of RH or of the pair correlation conjecture. For background see Montgomery–Soundararajan, https://arxiv.org/abs/math/0409258 (conditional higher-moment framework, not a verified effective claim at all ranges).

Archive: Witt Cramér-scale loss 8f2706026ff8244414d91984587e5014efdb74c7; cube-spaced short-interval branching 1592d9385a66feaf4a8eaf5d5d6a4d58be6762a9; exact GRH prime-square knots 6daed5b188df02571501c3e9383440c54f48b44b. The peer fourth-moment proof supplied the square-root test; variable trial scale is the stronger conditional transfer. Empty window repayment is precisely the Gilbreath repeated marked window mechanism applied to prime gaps.
