# Exact near-floor tail for a locked pair with independent sign anchors

Take (kge1) independent opposite-sign pairs (pm\cos U_i), plus one independent locked pair (\cos(V-a),\cos(V+a)), with (0<a<\pi/2). All clocks are uniform on a circle. Let H be half of the range of the (2k+2) values. The [one-anchor floor of Euler](https://github.com/eliottcassidy2000/math/blob/0e9bf6032e3d0b8ec2ce6fb97eaabcf11ad506fb/research/euler-paley-locked-pair-with-sign-anchor-radius-floor.md) remains

    h₀ = min(cos(a)/2, sin(a)cos(a)).

More precisely, for fixed k,a, the probability of reaching (h₀+\varepsilon) is (C_k(a)\varepsilon^{k+1}+O(\varepsilon^{k+2})). With (s=\sin a), write
```
A = (2/pi)^(k+1) * 2^(k+1) / ((k+1)*s)
B = (2/pi)^(k+1) / ((k+1)*cos(2a)*s^(2k+2)).
```
The coefficient is **B** for (a<\pi/6), **A+B** for (a=\pi/6), and **A** for (a>\pi/6). Only evaluate B on the first two branches. At the transition the second contribution is (2^{k+1}) times the first. For a single sign pair at separation 60°, the coefficient is (80/\pi^2); at 90° it is (8\sqrt 2/\pi^2). This concerns the proposed phase model, not realization of a Paley face list with such a locked pair.

## Exact distribution integral

After reflection fold V to a uniform θ in [0,π/2]. Write b=cos(a)cos(θ), d=s sin(θ). After possibly reflecting all signs, the locked pair is b±d and the sign options have extremes ±X, where (X=\max_i|\cos U_i|) is independent of θ. The three possible extremal separations give

    H = max(X, d, (X+b+d)/2).

The CDF is therefore exactly
```
(2/pi) * integral_{theta in [0,pi/2], d<=r}
    [(2/pi)*arcsin(clamp(min(r,2r-b-d),0,1))]^k dtheta.
```
The same reduction to a named extremal state is used in [the sign-paired minimax range calculation](https://github.com/eliottcassidy2000/abstract-structures/blob/2fe965670ac2d02bb313ba1cc9300d72565918b5/abstract-concepts/paley-minimax-ambiguity-range-tail-crossing.md).

## Two different minimizing geometries

When X=0, the switch between (b+d)/2 and d occurs at θ*=π/2−a. Before the switch (b+d)/2 is strictly concave; after it d is increasing. Hence the only candidates for the minimum are θ=0, with height cos(a)/2, and θ*, with height cs. They tie exactly when a=π/6.

Near θ=0, the small-radius condition becomes (X+s\theta\le 2\varepsilon+O(\theta^2)). The other inequalities are slack, and θ is O(ε). Since (Pr(X\le x)=(2x/\pi)^k+O(x^{k+2})), this branch gives the coefficient (A) by integrating ((2\varepsilon-s\theta)^k) from 0 to (2\varepsilon/s) and multiplying by ((2/\pi)^{k+1}).

At θ*, put t=θ−θ*, so (d=cs+s^2t+O(t^2)) and (b+d=2cs-\cos(2a)t+O(t^2)). This branch minimizes only at or below π/6, so cos(2a)>0. To first order, (t\le\varepsilon/s^2) and (0\le X\le 2\varepsilon+\cos(2a)t). Integrate the kth power of the latter upper bound from (-2\varepsilon/\cos(2a)) to (arepsilon/s^2). Its final value is (arepsilon/s^2), giving (B). The two minimizing neighborhoods are disjoint at the tie, so their coefficients add. For fixed a in each stated regime the nonzero endpoint slopes make both Taylor errors O(ε^{k+2}).
