# The sharp power threshold for two-prime drift shells

The [shrinking-shell estimate](https://github.com/eliottcassidy2000/math/blob/f7d5fc8270dac0fdcb06f36ed384748ea5c9f734/research/gilbreath-shrinking-primorial-shell-power-saving.md) uses any effective irrationality bound for the two logarithms. Its converse identifies the optimal power, apart from the boundary. The [marked-residue extension](https://github.com/eliottcassidy2000/math/blob/6b6c3d7d3a24653af438c4b82dded9d9fd69008c/research/gilbreath-shrinking-shell-marked-exponent-residue-law.md) can also keep moduli growing at an explicit rate.

Fix distinct primes p and q. Write a=log p, b=log q, θ=a/b, and let Q_j be the continued-fraction denominators of θ. Set
```
τ_* = limsup log(Q_(j+1))/log(Q_j).
```
This is the irrationality exponent of θ minus one. It is at least one and finite by the [linear form in logarithms bound](https://iopscience.iop.org/article/10.1070/IM2000v064n06ABEH000314) used in the earlier estimate. A fixed shift c, for example the logarithm of a minimum-drift multiplier, is harmless.

**Sharp threshold for power widths.** Consider c+an+bm for positive integers n,m and a shell (T−T^(−α),T]. If 0<α<1/τ_*, the shell has the uniform asymptotic T^(1−α)/(ab), uniformly as T grows, and the scaled depth and the two named log shares have the stated independent uniform interval and simplex laws. If α>1/τ_*, there are arbitrarily high **empty** shells of this exact width. This determines the supremum power for a uniform relative asymptotic; no assertion about the boundary exponent itself is made.

## Upper bound below the threshold

Choose τ>τ_* with α<1/τ. Then Q_(j+1)≪Q_j^τ. The interval discrepancy of N rotations by θ is O(N^(1−1/τ)): split the orbit into continued-fraction blocks, each contributing O(1), and sum min(N/Q_j,Q_j^(τ−1)). Splitting at Q_j=N^(1/τ) bounds both sums because every second denominator at least doubles. This is uniform in the initial phase.

Up to O(1) possible n close to the terminal boundary at m=1, each n=1,…,(T−c)/a contributes precisely when ((T−c)/b−nθ) mod 1 lies in [0,T^(−α)/b). Thus the count is the claimed main term with O(T^(1−1/τ)) error. Restricting the named exponent share to an interval restricts n to a consecutive segment; restricting the log-depth restricts the rotation interval itself. The same bound applies to each rectangle and proves the joint limit. A fixed starting exponent offset or a sign-dependent multiplier simply shifts the initial phase.

## Empty shells above the threshold

Choose τ'<τ_* with ατ'>1, and take infinitely many convergents P/Q with successor denominator Q'>Q^τ'. Put H=floor(Q'/16). For all 0≤n≤H,
```
distance(nθ, nP/Q modulo 1) < 1/(16Q).
```
The latter points lie on the Q-point rational mesh. Let T range over the full interval [c+aH−b,c+aH]. The phase (T−c)/b mod 1 traverses the entire circle, and every n that could contribute to a shell ending there is at most H. Choose T with phase midway between adjacent mesh points. Its backward shell interval of length T^(−α)/b is eventually shorter than 1/(4Q), because T is comparable to Q' and ατ'>1. It stays disjoint from all nθ mod 1. Hence the whole shell is empty. In fact the same construction leaves an empty interval of log-width comparable to 1/Q at heights comparable to Q'.

## Growing marked moduli below the threshold

For any fixed τ>τ_* as above, now prescribe n and m modulo a common modulus M that may grow. Rescale n=r+Mn', m=s+Mm' and divide the log comparison by M. The shifted radius is T/M−O(1) and the width is ℓ/M. The same rotation and discrepancy bound give, uniformly over residue pairs, a main count ℓT/(ab M²) and relative error
```
O( M^(1+1/τ)/(ℓ T^(1/τ)) + M/T ).
```
The first term absorbs O(1) endpoint changes. Under its vanishing condition the marked residue pair is asymptotically uniform even in total variation (sum the relative errors over all M² pairs), independently of depth and shares in the usual fixed rectangles. Thus for ℓ=T^(−α), M≤T^β, the sufficient condition is α+(1+1/τ)β<1/τ. A joint auxiliary-prime read still pushes forward to its image subgroup, not in general to independent marginal cosets.

These are local statistics of smooth drift phases, not primes or a leading-wall proof. The obstruction comes from continued-fraction grid holes in the same fixed marks, not merely from counting how many phases fit inside a unit interval.
