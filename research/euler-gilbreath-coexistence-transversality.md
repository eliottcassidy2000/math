# The certified deficit switch is transverse and cannot reverse within the two-lane window

Combine [the certified bracket](https://github.com/eliottcassidy2000/math/blob/aabfd62afe98a1e9c994a985cf5cd0122dfacb09/research/gilbreath-first-homogeneous-switch-certified-bracket.md) with [the two-lane window](https://github.com/eliottcassidy2000/math/blob/5a81f971e2915e0e4e5a7a1b4ce19ab12c3ada2d/research/euler-gilbreath-two-lane-window-certified.md). The equal split is the unique maximizer up to permutation for D_*<D≤1.04, regardless of bank size. The optimal total gain is not differentiable at D_*: its left derivative is strictly smaller than its right derivative.

## A strict monotone comparison for each centered split

Write t=2z−z². From the curvature formula in [the continuum proof](https://github.com/eliottcassidy2000/math/blob/ac68ef157f969a662cbdb0d3f3e2c2f77f0236a6/research/gilbreath-heterogeneous-deficit-full-envelope.md), an exact rearrangement gives

    Δ''(z)/2 = (3−t)/(1+t)^2 − ∫_0^1 s²/(1−t s²) ds.

Indeed the original expression is (1+5t)/(t(1+t)^2)−artanh(√t)/t^(3/2); subtract the constant 1 from artanh(√t)/√t and integrate its remainder. The rational term decreases strictly, and the integral increases strictly, as t increases from 0 to 1. Thus Δ'' is strictly decreasing, and Δ' is strictly concave.

At total D>1 and deviation v≥0 from the equal split, put g(D,v)=Δ(D/2−v)+Δ(D/2+v)−2Δ(D/2). The allowed interval 0≤v≤1−D/2 shrinks as D increases. For every fixed v>0, the derivative in D on the common feasible interval is strictly negative by strict concavity of Δ'. This also holds at a boundary by continuity of Δ' at the endpoints. Therefore once equality maximizes, it strictly beats every nonzero feasible split at all larger totals in the two-lane window.

At D_* there is a distinct competing optimum v_*>0 by [coexistence](https://github.com/eliottcassidy2000/math/blob/8113eba9d355c8e91f337dd9d0a2173c13ef701a/research/gilbreath-deficit-first-homogeneous-coexistence.md). It is interior, since a lane of deficit 1 can improve by donating to the other positive lane. All optimizing deviations near D_* stay within one compact interior interval: otherwise a subsequence would give a saturated optimum at D_*. The value is then a maximum of a differentiable family on a common compact feasible interval. Its one-sided derivatives are the minimum and maximum D-slopes among the maximizing splits at D_* (expand uniformly and pass to a convergent subsequence of maximizing splits). The equal split has slope Δ'(D_*/2), strictly above the D-slope of each unequal maximizer by strict concavity of Δ'. This proves the strict corner and does not require uniqueness of the unequal branch at the switch.

This is a finite lane optimization in the Gaussian model, not a prime estimate.
