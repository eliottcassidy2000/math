# The opposite-pair correlation cannot be averaged away at prime squares

The [four-slot optimal first-moment law](https://github.com/eliottcassidy2000/math/commit/53c4ebb648995c4ea0922e0f5cd1dca844cac968) pays a compulsory pair before correcting the other marginals, and [the target-sensitive thinning result](https://github.com/eliottcassidy2000/math/commit/5d30998d85d21fc990caf5bc5dc71fc310b04005) found the −1/3 contrast eigenvalue in that construction. **It is not a byproduct of that law.** For every exchangeable four-slot law with exact uniform marginals modulo p^a, a≥2, salt the target as follows: mod p, choose distinct marked c,d with c+d=S≠0 and J=c³+d³. For prescribed lifts of (S,J), the marked contrast has pair Rayleigh quotient between −1/3 and −1/3+4/(3p), for **every** such law. In particular no family of marginal corrections will make the pair law tend to independent on all these targets.

After depressing a cubic and fixing the first moment, the same argument applies to its full scalar mark, at primes of good degree. The conclusion is a two-slot correlation obstruction, not a proof that density above 2/3 or 3/4 is necessary for all-target thinning.

## Only two unbalanced patterns

At p, fixing an occurrence of c leaves three indices whose sum is d and whose cubes sum to d³. By the identity (a+b)(b+c)(c+a)=[(a+b+c)³−a³−b³−c³]/3, those three include an opposite pair and the remaining input d. The same holds exchanging c,d. Thus any tuple with unequal counts of c and d is a permutation of one of
```text
(c,c,−c,d)    or    (d,d,−d,c)
```
(the count difference can be 2 when one of the two labels is zero). Since S≠0 and c≠d, c² and d² differ. Each pattern has three identical square slopes and one different slope, at the minority marked input. This repeats exactly the defect in the two-row Jacobian after the minority input is pinned.

## One additional digit prices the exceptional pattern

Fix one of these root patterns and choose ordinary integer representatives a_i. Lift the entries to a_i+p u_i modulo p². The first target fixes sum u_i mod p. In the cubic target,
```text
sum (a_i+p u_i)³ = sum a_i³ + 3p sum a_i² u_i  (mod p²).
```
Writing A for the majority square slope and B for the minority square slope, the second sum is A sum u_i+(B−A)u_minor. Its required value therefore fixes one unique residue for u_minor. This constraint is independent of the ordering of the pattern. Thus each unbalanced type requires the appearance of **one specified residue modulo p²** in some slot. The two possible types and four uniform marginals give total probability of unbalance at most 8/p², also at any later precision by projection. Exact uniformity, not approximate rank computations, forces this cost.

## The Rayleigh quotient

Let phi=1_c−1_d read only the inputs modulo p; write Z=sum_i phi(x_i). Uniform marginals give mean zero and E phi²=2/p. We have |Z|≤2 and Z vanishes outside the unbalanced patterns, hence E Z²≤32/p². Exchangeability gives
```text
E Z² = 4·(2/p) + 12 E[phi(x_1) phi(x_2)] .
```
Divide the pair term by E phi² to obtain the claimed interval. If one starts with a nonsymmetric law, averaging its slot permutations preserves both the constraints and uniform marginals, so the same obstruction holds for its averaged pair operator. This is the exact boundary at which the [uniform CRT pair mixing method](https://github.com/eliottcassidy2000/math/commit/e5655412ec71c7b156259437977946a506086180) stops applying to the full marked model. The quotient is a marked two-sheet carry, in the same precise sense that [the K4 Artin lattice](https://github.com/eliottcassidy2000/math/commit/77bd0a57b450b950b1d88f2fcff0908f847a4b96) cannot be inferred from its rational split alone.
