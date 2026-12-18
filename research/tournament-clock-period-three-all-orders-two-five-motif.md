# The 2,5 motif realizes every projective order q ≥ 5 at least field degree

In a period-three Dirichlet clock, use λ=2 and write the recurrence coefficients a,b,c (positive masses mean a,b,c<2). For each integer q≥5 set T=2 cos(π/q) and
```
(a,b,c) = (0, -T+1/T, -1/T).
```
The three masses (2−a,2−b,2−c)/2 are positive and distinct. The exact zero set is {0,2,7} modulo 3q. Thus the cyclic zero gaps are (2,5,3q−7), and the projective order is exactly q. This extends [Littlewood's first q=5 example](https://github.com/eliottcassidy2000/math/blob/c1844f49cfae6009c4c2c2411930f19b168fd501/research/littlewood-tournament-clock-three-phases-denominator-three-and-four.md) without requiring a classification of all larger gap types.

For a fixed phase origin and marks at 0,2,7, the same formulas describe *all* positive ordered mass ratios at projective order q, allowing every primitive trace T=2 cos(πk/q), 1≤k<q, gcd(k,q)=1, but retaining just:
- positive T with T>√2−1;
- negative T with |T|>1/2.

For q≥5 these admissible profiles are all distinct and have three distinct masses. Negative traces are not presumed redundant: their positivity threshold is different.

## Proof

The zero at 2 forces a=0. Starting (x_0,x_1)=(0,1), the next values through x_7 are 0,−1,−c,1,b+c,c(b+c)−1. Thus the zero at 7 forces c(b+c)=1. The period trace is abc−a−b−c=−b−c=T. This gives the displayed coefficients. If T>0 the only positivity restriction is b<2; if T<0 it is c<2. A coefficient repeats only at T²=1 or 2, which are the smaller projective orders three and four. The choice T=2cos(π/q)>√2 works uniformly.

A real elliptic period matrix of exact projective order q preserves no real line under any non-scalar power. In each of the three spatial phases, one observed zero therefore gives the only zero of that phase modulo 3q. The three observed positions have distinct residues mod 3. This proves the exact mask, not just containment.

## Minimal coefficient field

For any period-three profile over a real number field K with λ=2 and projective order q, the trace T belongs to K. Its degree is φ(q)/2 for odd q and φ(q) for even q, by the [real cyclotomic trace calculation](https://github.com/eliottcassidy2000/math/blob/f474372e0bd200c1913bafdee14fb766fbb87bb0/research/heraclitus-dark-poles-algebraic-degree-bounds-repeat-gcd.md). The construction defines every coefficient over Q(T), so it realizes all three marked phases with three distinct masses at the **minimum possible field degree**, for every q≥5. This degree concerns the field containing the material data and spectral parameter, not a claim that rational material can supply the same pole. The identities a=0, c(b+c)=1 and tr(M)=T give a symbolic replay uniform in q.
