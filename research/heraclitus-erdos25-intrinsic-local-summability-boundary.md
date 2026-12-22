# Optimizing the heavy boundary over all core choices in Erdős #25

For [Chojecki’s delayed sieve](https://www.ulam.ai/research/erdos25.pdf), let B_i be the full undelayed congruence cylinder a_i mod n_i in the profinite integers. Call a basic clopen cylinder U *summable* if the rows actually meeting it satisfy
```
sum_(i: B_i meets U) 1/n_i < infinity.
```
Let K_* be the complement of the union of these cylinders. It is the intrinsic obstruction for the [surviving heavy-boundary criterion](https://github.com/eliottcassidy2000/math/blob/7ad097420455684d3f3812ee0b610a8f10b1b2ef/research/heraclitus-erdos25-surviving-heavy-core-boundary.md). In fact:
1. Every allowed core factorization has heavy boundary containing K_*.
2. There is **one** factorization with heavy boundary exactly K_*, even for infinitely many overlapping summable charts.
3. The natural-density deficit is therefore at most mu(S intersect K_*), with S the undelayed profinite survivor. This bound does not solve #25 for the cases where the surviving defect has positive mass.

## Why this boundary is unavoidable

For any fixed cores d_i dividing n_i, write C_i for the core cylinder and q_i=n_i/d_i. A point outside the associated heavy boundary has a basic neighborhood U of modulus D with F=sum_i 1_(C_i)/q_i bounded there. A row meeting U has its core meeting U as well, and the latter intersection has Haar measure at least 1/(D d_i). Integrating F gives summability of all full rows meeting U. In particular the point lies outside K_*.

Conversely, for one summable cylinder U of modulus D, the choice d_i=gcd(D,n_i) makes F constant on U with value sum_(B_i meets U) d_i/n_i, which is finite. This alone permits different factorizations on different charts; the next construction makes them coherent.

## A single choice works at all summable charts

Enumerate the summable cylinders U_1,U_2,..., with respective moduli D_j. A finite nonempty list can be repeated; if it is empty the first result already forces equality for every factorization. Put Q_k=lcm(D_1,...,D_k). By summability choose strictly increasing starts N_k so that
```
Q_k * sum_(i>=N_k : B_i meets U_j) 1/n_i <= 2^(-k)  for every j<=k.
```
For N_k<=i<N_(k+1) choose d_i=gcd(n_i,Q_k), using arbitrary divisors before N_1. Fix U_j and x in U_j. If a row from block k>=j contributes at x, then x matches the row on d_i, hence on gcd(n_i,D_j) (which divides d_i). CRT shows B_i meets U_j. The contribution of the whole block is therefore at most Q_k times the displayed reciprocal tail, at most 2^(-k). The earlier finitely many rows are uniformly bounded. Thus F is locally bounded on every summable chart, proving equality with K_*. Apply the earlier surviving-boundary estimate to this one factorization.

This sharpens the interpretation of the core/private arithmetic decomposition: the private factors can be chosen to detect every open region where the ambient reciprocal tail is already summable. Any improvement beyond K_* must use cancellation, occupancy, or first-kill information rather than just another choice of core divisors.
