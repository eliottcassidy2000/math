# Exact low-deficit envelope and stability for heterogeneous weights

Let z=1−sech y be a lane's balance deficit, and let Δ(y)=−log cosh(2y)+2y tanh y. In [the sharp-penalty calculation](https://github.com/eliottcassidy2000/math/blob/c3196627e0a03f95710fac4254b58332126e7808/research/gilbreath-heterogeneous-balance-sharp-penalty.md), put M=max Δ/z and choose any maximizing imbalance y*, with z*=1−sech y*>0. For any prescribed mean deficit 0≤d≤z*, the exact supremum of the normalized Gaussian crossover coefficient is

    (1−d) exp(M d/3).

Here normalized means divided by the all-balanced coefficient. This is a supremum over lane mixtures, or over weighted proportions; finite arrays approximate it by rational proportions. Indeed the lanewise inequality Δ≤Mz gives the upper bound. For equality, put fraction d/z* of lanes at y*, and leave the rest exactly balanced. Thus the optimal linear exponent is only the tangent at zero: the full optimal log loss for that interval is

    (1−M/3)d + d²/2 + d³/3 + … .

There is an exact stability certificate valid for every d>0: reweight each lane by its share of the total deficit. The coefficient divided by the bound (1−d)exp(M d/3) is

    exp(−(d/3) E_deficit [ M−Δ(y)/z(y) ]).

In particular, if the logarithmic loss from the envelope is at most ηd, the fraction of the total deficit carried by lanes with Δ/z≤M−g is at most 3η/g, for every g>0. Thus it is the imbalanced lanes' contribution to the deficit, not their fraction of the entire bank, that must concentrate near maximizing imbalances. This does not require or assert uniqueness of y*. Nor does it assume the low-deficit envelope remains achievable above z*.

This is an optimization of the limiting Gaussian model. It does not make an estimate for primes.
