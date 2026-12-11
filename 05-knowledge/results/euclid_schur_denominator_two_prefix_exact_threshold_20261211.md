# Only two prefixes maximize the Schur enclosing-arc cutoff

This sharpens [Hadamard's prime-prefix reduction](https://github.com/eliottcassidy2000/math/commit/68493e3c16934cc5b312dc8503cccbdf7579f7e2) for stripping the **largest** prime Q. It concerns the enclosing-arc bound, not the possibly stronger geometry of the actual contrast corners.

Order the retained primes increasingly. For a squarefree prefix denominator d, put g=1−sum_(retained p not in d) 1/p. Treat a nonpositive gap as score zero. Of the prefixes with positive gap, only the **first two** need be tested (only one if it is the last prefix). All remaining exact enclosing-arc scores strictly decrease. Each candidate also gives a closed rational cutoff for Q, without scanning possible Q primes.

## Exact monotonicity after the second candidate

For x>=0 put f(x)=x²/4−dist(x/2,Z)². The exact score is E(d,g)=f(Qg)/(dQ), with quadratic leading term A(d,g)=Qg²/(4d) and loss at most 1/(4dQ).

Suppose the most recent included prime is p and g>=1/p. On adding the next retained prime q>p, the new denominator is dq and the gap increases by 1/q. We have
```
E(d,g)/A(d,g) >= 1−(p/Q)²,
E(dq,g+1/q)/A(d,g) <= (1+p/q)²/q.
```
For q>=5, p<=q−2 and Q>=q+2. The first ratio is at least 8q/(q+2)²>4/q; the second is strictly below 4/q. Thus the exact score strictly decreases.

For q=3 necessarily p=2. If Q>=11, compare 1−(2/11)² with (1+2/3)²/3=25/27. For Q=5 or 7 let x=Qg>=Q/2. On its linear pieces f has slope the nearest integer to x/2, increasing by one at successive odd integers. Therefore 3 f(x)−f(x+Q/3) is nondecreasing for x>=Q/2: the shifted slope increases by at most one for Q=5 or two for Q=7, and the starting slope is respectively at least one or two. At x=Q/2 the difference is 1/6 for Q=5 and 1/2 for Q=7. This gives strict decrease in the exceptional cases too.

The second positive prefix (if present) just incorporated a prime p after a previously positive gap, so its new gap exceeds 1/p. This remains true at all subsequent prefixes. Combining with the published reduction to prefixes proves the two-candidate result. Prefixes with a denominator divisible by Q cannot certify stripping and are omitted as in the original argument.

## Exact rational cutoff

Since f(x)=max_(m>=0 integer) m(x−m), the strict stripping condition E(d,g)>1 is equivalent to
```
Q > Qcrit(d,g) := min_(m integer, m*g>d) m²/(m*g−d).
```
For continuous m>d/g the objective decreases up to 2d/g and increases thereafter (differentiate). So test only floor(2d/g) and ceil(2d/g) that satisfy the domain condition. In total the full denominator family uses at most two prefixes and four integer evaluations.

For the retained primes {2,3,5,7,11,17}, the only candidates are d=2 and d=6. The winning threshold is at d=6, m=23, namely 3462305/37113 = 93.236385...; therefore **97**, not just the previously demonstrated 101, is already stripped by this denominator family. This only certifies the mixed-chart cutoff; the observation classes of the remaining pure chart still depend on its retained base.
