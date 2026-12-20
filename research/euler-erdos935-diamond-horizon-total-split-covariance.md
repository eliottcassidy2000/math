# Horizon-dependent coupling in the diamond macro component

The [first horizon corrections](https://github.com/eliottcassidy2000/math/blob/e34beea229c45dcbdbb549cefda8e460b3b09c12/research/erdos935-diamond-horizon-nonmonotonicity-edge-correction.md) sharpen the endpoint laws of the [diamond activation mixture](https://github.com/eliottcassidy2000/math/blob/41f17f3e67a792864a9c6831597238b39044b87a). Although normalized endpoint total and split are independent in both horizon limits, at finite horizon their dependence is detectable. In fact their covariance changes sign.

Use original endpoint surpluses a,d, normalized total T=(a+d)/Z and split U=a/(a+d). Put Q=U(1−U), a balance statistic (zero at the extremes and 1/4 at an equal split). In the macroscopic component,

    Cov_Z(T,Q) = c_small Z + O(Z²)             as Z→0,
    Cov_Z(T,Q) = I/(9 f∞ Z) + o(1/Z)          as Z→∞,

where c_small>0, and I<0 and f∞=64/729 are the boundary integral and bulk density from the horizon correction. Therefore at least one positive finite surplus makes these observables uncorrelated. No uniqueness or independence at that surplus is claimed.

## Small surplus

At Z=0 the limiting T is Beta(6,1), independently of U with density proportional to 1/(2+Q). The first-order correction to the density relative to this product, before normalizing, is 1+ZT ℓ(Q)+O(Z²), where

    ℓ(q)=−11/2+6q+(4−7q)/(2(2+q)).

The correction to the radial prefactor is constant in the coordinates and disappears on normalization. For independent random variables and this first-order product tilt, expansion of the three expectations gives

    c_small = Var_0(T) Cov_0(Q,ℓ(Q)).

Indeed the covariance derivative is E_0[(T−E_0T)(Q−E_0Q)Tℓ(Q)]. The Beta variance is 3/196, and ℓ'(q)=6−9/(2+q)²>0 on [0,1/4], so the split covariance is strictly positive. This uses the named split, not merely the endpoint sum in the denominator.

## Large surplus

Use the signed edge correction from the preceding note:

    E_Z φ=E_∞φ + [2I/(f∞Z)] (∫_0^1 [φ(t,0)+φ(t,1)]dt−2E_∞φ)+o(1/Z).

The limiting variables are independent with T~Beta(2,1), U uniform, so E_∞T=2/3 and E_∞Q=1/6. Use the centered test φ=(T−2/3)(Q−1/6). Its bulk mean is zero and its boundary integral is twice (−1/6)∫_0^1(t−2/3)dt=1/18. This gives **I/(9 f∞ Z)** for the covariance to first order. Replacing the limiting centers by the exact means only changes the answer by O(1/Z²). The sign is negative since the boundary correction depletes extreme splits. Continuity in Z follows by writing the macroscopic integrals on the fixed unit triangle with their smooth Z-dependent densities and a positive normalization.

The result concerns the isolated macroscopic component after taking the activation limit at fixed surplus. It is not a statement about raw prime starts.
