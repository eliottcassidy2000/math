# Exact off-center transport envelope with both displacement moments fixed

[The off-center threshold theorem](./project-zeros-off-center-fixed-w-and-fixed-square-transport.md) identifies when the simple bound w−v is attainable, and the constant-displacement endpoint. The intervening regime has an exact solution too: a quadratic formula in the lost endpoint contribution, attained by a three-point coupling.

On [0,1] take E X=E Y=μ, w=E|Y−X|, v=E|Y−X|², and set
     
    p=min(μ,1−μ),  a=w/2,  P=p(1−p),
    v₀=a²/P,  K=1−a(1−2p)/P.

Assume 0<p≤1/2 and 0<w≤2p. If v≥v₀, retain the prior sharp answer w−v. For w²≤v<v₀ put r=v₀−v and
     
    L = [P(1−K²)+r − sqrt((P(1−K²)+r)²−4Pr)]/2.

Then the **exact** supremum of |E(Y²−X²)| is
     
    w − v − 2L.

At v=w² the loss is L=a(1−2p), giving the known value w(2p−w). The centered case p=1/2 has no intervening regime. This formula applies to the optional numerical transport comparison with these specified inputs; it does not assert any new Lean identity.

## Reduce to one positive loss parameter

Reflect and swap as needed to take μ=p and optimize g=E(Y²−X²) in the positive direction. Each displacement direction carries first moment a. The upward-moving mass U must exceed p below the threshold: if U≤p, Cauchy on upward and downward separately gives v≥a²/[U(1−U)]≥v₀. Thus we can move Y to zero on all downward and stationary pairs, and restore the required Y mean p by increasing Y on upward pairs (their Y capacity is U>p). Keeping d=|Y−X| and the sign of motion, this never decreases g, retains all means and displacement moments, and keeps X in [0,1]. On each upward pair with displacement d, split its Y value between d and 1. This preserves g since its integrand is linear in Y at fixed d.

We now have just three types: upward to 1, upward starting from 0, and downward to 0. Let y be the total displacement on the upward-from-zero type, and let y−L be its second displacement moment. Thus L≥0, and with our placement of Y,
     
    g=w−v−2L.

The upward-to-one type has mass p−y and displacement a−y. For L>0, write t=(y−L)/y, so y=L/(1−t). Upward-from-zero mass is at least y/t by Jensen, with equality by taking displacement t there. Therefore the largest available downward mass is
  
    1−p+y−y/t = 1−p−L/t.

Applying Jensen to both remaining types, the minimum possible squared displacement for a given L and t is exactly
  
    F_L(t)= (a−y)²/(p−y) + y t + a²/(1−p−L/t).

The lower bound is attained with constant displacements on all three types. Feasibility of the proposed masses and displacements is exactly
  
    L/(1−p−a) ≤ t ≤ 1−L/a,

with zero types interpreted by continuity. Indeed y≤a makes the upper-type displacement nonnegative and at most one since a≤p, and downward mass at least a is precisely the lower t bound. At L=0 this formulation is read by its limit; zero active middle type is allowed.

## Solve the constrained minimum

With α=1−a/p and γ=a/(1−p), expansion of the two fractions gives
     
    F_L(t)= v₀−L +
         L [ α²/(1−t−L/p) + γ²/(t−L/(1−p)) ].

The two denominators sum to 1−L/P. Their optimal ratio is α:γ, by Cauchy, yielding
  
    F(L)= v₀−L + L K²/(1−L/P),    K=α+γ.

The unconstrained optimizer t is affine in L, starting at γ/(α+γ) when L=0 and ending at t=w when L*=a(1−2p). It satisfies both affine feasibility bounds at these endpoints, hence throughout the interval. If α=0 the upper fraction is read as zero at the boundary and the upward-to-one type can vanish; the same construction holds. For p<1/2 and w>0, F decreases strictly from v₀ to w² on [0,L*], because its derivative is −1+K²/(1−L/P)², reaching zero at L*. Thus no loss below the unique solution of F(L)=v can realize the specified displacement moments. At that solution the three constant-displacement types give equality. Rearranging F(L)=v gives the stated smaller quadratic root.

The three atoms are physically marked: one uses a top endpoint, one starts at the bottom endpoint, and one lands there. This extends the [common-center subquadratic switch](./project-zeros-sharp-subquadratic-transport-moment-transition.md) in a distinct direction. It is also different from the [free multi-chart partition gluing](./project-zeros-symmetric-circle-transport-exact-partition-gluing.md) and from the [exact integer driver transport](./gilbreath-depth118-step30-step210-identical-parity-integer-first-budget.md), though all three retain a fixed input that an unmarked summary loses.
