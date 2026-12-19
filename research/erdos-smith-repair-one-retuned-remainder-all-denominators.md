# One retuned remainder repairs all all-but-one Smith denominators

The [price-neutral repair](erdos-all-but-one-smith-denominator-price-neutral-repair.md) is obstructed whenever 4 divides D **if each old remainder is forced to be its missing prime**. This is not an obstruction in the incidence geometry. Change just one of the original remainders, leaving its visible-prime set unchanged, and then one additional all-visible remainder gives a price-neutral nonnegative integer optimum for **every** D≥2. For 4|D, one retuning is necessary by the earlier fixed-menu obstruction.

Choose D+1 distinct large primes p_i with p_i≡−1 mod lcm(D,4), and r=∏p_i. Let s_i=p_i for i>1 and s₁=m p₁, where m=1 for odd D and m=D−1 for even D. Take all primes above m so the old incidence remains J−I. Set
```
C = (r + Σs_i)/D.
```
The numerator is congruent to (−1)^(D+1)−m=0 mod D. The old unique optimum in integer-scaled units still has exact denominator D: writing B_i=L/(p_i−1) for L=lcm(p_i−1), the old masses are ΣB_i/D−B_i. At every prime divisor of D the normalized B_i are one common nonzero residue (for 2 use p_i≡3 mod4), and their sum is nonzero since there are D+1 slots.

Choose p₁ in a thin upper interval and all other primes in a much thinner lower interval, all arbitrarily large and with sufficiently small total relative width. The fixed-modulus prime number theorem gives this even in the common progression. With w_i=s_i/p_i, the ratio Σ_(j≠i)w_j p_j/p_i is close to the integer Σ_(j≠i)w_j, but never equal to it: p₁ is above the weighted mean of the other primes, while for i>1 the contribution of p₁ makes the weighted mean of the remaining primes lie above the whole lower interval. Choose the total width to put each ratio within distance strictly less than one of its centered integer. Then none is an integer, so gcd(C,r)=1. Large narrow primes ensure 1≤C<r and positivity of the old primal and dual.

Indeed the dual prices are C−s_i, whose sum is r+C. The new remainder C has exactly that cost and sees every prime. The earlier integral repair applies unchanged: put w=max_i B_i, old masses w−B_i and new mass ΣB_i−D w. This hits all obligations exactly at the old price. The retuning is a *replacement*: also leaving the cheaper old remainder p₁ in its menu would undo the retuning.

## Explicit denominator-four witness

For primes (103,107,127,131,139), replace remainder 139 by 417. Then r=25,486,536,403 and C=6,371,634,322, coprime to r. After clearing demands by L=169,721,370, the old optimum has masses
```
(491749,742909,1759509,1925293,2228029)/4.
```
The repaired old masses are (0,62790,316940,358386,434070), with 491749 on the new remainder. Exact arithmetic checks each obligation and the equality of prices. With identical menus at every named site this does not require a missing-degree anchor. This is still exact comparison optimization, not a realization by nearby integers.
