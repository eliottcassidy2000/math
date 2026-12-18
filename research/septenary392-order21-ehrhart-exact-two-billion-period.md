# Counting the banks, not just their scales: an exact Ehrhart period

On the named 392-row carrier with order-21 symmetry, let A(d) count all nonnegative integer lifts of dD (including the zero bank at d=0). It is a degree-two Ehrhart quasipolynomial. Its minimal quasiperiod is **1,971,122,580** and its leading coefficient is **168967/11826735480**. Thus A(d)=168967 d²/11826735480+O(d). This is independent of the [small positivity conductor](https://github.com/eliottcassidy2000/math/blob/84932bb0b3685155c52c27d6cbf8d2acbdd2bfd3/research/septenary39-order21-carrier-392-exact-conductor-302.md) and the [27 primitive banks](https://github.com/eliottcassidy2000/math/blob/bf6ab36376b8a6b6a50f7f0a89ea3bbb3b732693/research/septenary392-normalizer-hilbert-basis-27.md). For example there is one bank at scale 16 and two at 317. Everything here concerns the named symmetric carrier, not unrestricted width 39.

Use the congruence coordinates k=(u−4d)/12 and l=(v−17u−296d)/480. At d=1 the six ray intersections give a rational hexagon in (k,l); bank counting is exactly the number of lattice points in its d-fold dilation. In (u,v) the slice lattice has area 5760, so the shoelace area divided by 5760 gives the stated leading coefficient. The primitive lattice ray heights below give the upper bound on the quasiperiod by their least common multiple. To see that no period collapse occurs, compute the graded generating function by the fan below.

## Exact rational generating function and noncancellation certificate

Use the cyclic ray list
```
[[60,0,0],[2412,336,144],[1629,696,576],[84,36,36],[135,24,48],[258,0,48]]
```
There are four closed cones (0,1,2),(0,2,3),(0,3,4),(0,4,5). Their indicator sum overcounts by exactly the indicators of the three internal faces (0,2),(0,3),(0,4); this also holds on the common ray or origin. For any one of these seven cones use its primitive rays r_i and numerator N_T(z) counting the congruence-lattice points in {Σ t_i r_i : 0≤t_i<1}, by the height d. Divide N_T by the product of (1−z^height(r_i)). The four simplex numerators have total coefficients 972,45,9,12; the three face totals are 1,9,1. Combining over the six-factor common denominator gives a numerator of degree 4562.

For a direct replay, loop d from 0 to one less than the sum of the relevant heights, then u=4d mod 12 in [0,d] and v=17u+296d mod 480 in [0,d]. Each ray has 0≤u,v≤d, so these are safe bounds. Test the three barycentric ratios by Cramer's rule in exact integer arithmetic. For a two-ray face with generators a,b, require p·(a×b)=0 and use numerators p·(b×(a×b)), p·((a×b)×a), and common denominator |a×b|². The membership test in both cases is 0≤numerator<denominator for every ratio. Then add or subtract numerator with all missing denominator factors.

The crucial nonzero evaluations of the *combined* numerator are given as [ray height, prime, residue of exactly that multiplicative order, numerator residue]:
```
[[60,61,2,45],[2412,7237,8,6629],[1629,3259,9,937],[84,337,227,319],[135,271,36,81],[258,1033,625,121]]
```
Thus none of the six primitive orders cancels: if the numerator were divisible over the integers by its cyclotomic polynomial, the corresponding residue evaluation would vanish. Conversely the denominator has no poles except roots whose orders divide a ray height. The minimal period is therefore exactly the least common multiple. The leading coefficient also follows algebraically: the combined numerator has zero binomial moments of orders 0,1,2, and order-3 binomial moment −19708310880. Divide its negative by twice the product of the six heights to recover the leading term. The first 600 generating-function coefficients were compared with direct two-coordinate enumeration.
