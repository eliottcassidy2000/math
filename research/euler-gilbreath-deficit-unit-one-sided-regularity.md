# The optimal finite-bank value is C¹ but not C² at unit deficit

Let G(D) be the optimal total lane gain for a bank of at least two lanes. By [global selection at unit deficit](https://github.com/eliottcassidy2000/math/blob/3028d6bae03c8be4a93b6f0e061850788672dfa1/research/gilbreath-unit-deficit-global-exceptional-branch.md), the same formulas hold for every such bank near D=1. For ε↓0 and L=log(1/ε),
    
    G(1−ε) = log 2 − ε² log(2/ε) + O(ε⁴L),
    G(1+ε) = log 2 + (8/3) ε² + (64/9) ε²/L + o(ε²/L).

The left formula follows by integrating Δ'(1−v)=2v(log(2/v)−1/2)+O(v³log(1/v)) from v=0 to ε; the constant contributions cancel exactly. The right formula combines Δ(ε)=(8/3)ε²+O(ε³) with the gain from the unique peeling branch.

There is also a direct curvature comparison. Below one, G''(1−ε)=−2log(2/ε)+3+O(ε²L), by the exact derivative of the one-lane gain. Above one write the optimal deficits x=ε+v and y=1−v, so Δ'(x)=Δ'(y). Differentiating this equation and x+y=D gives

    G''(D)= Δ''(x) Δ''(y) / [Δ''(x)+Δ''(y)].

The denominator is nonzero on the branch since Δ''(x)→16/3 and Δ''(y)→−∞. Therefore G''(1+ε)→16/3. The derivative of G tends to zero from both sides, so G is C¹ with a logarithmically divergent negative curvature on the left and finite positive curvature on the right. More precisely the sharp modulus is ε log(1/ε): G' is not locally Lipschitz, but is locally Hölder for each exponent less than one. The latter follows by integrating the bounds on G'' over subintervals; the largest integral for a fixed small length on the left occurs adjacent to the singular endpoint.

This is a phase transition of the finite Gaussian coefficient optimization, not of any prime statistic.
