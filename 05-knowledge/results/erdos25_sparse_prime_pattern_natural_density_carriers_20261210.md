# Sparse prime patterns give natural-density carriers for Erdős #25

2026-12-10. Extends [the infinite-core carrier construction](erdos25_infinite_collision_core_carrier_erdos_20261210.md)
from logarithmic to **ordinary natural density** on a class of signed
infinite-core selectors. The carrier can test arbitrary Boolean combinations
of sparse prime divisibility bits, not just say that one of the primes divides n.
This is a restricted family, not the full density conjecture.

## Total variation for the whole address

Take distinct primes p_j with Σ_j 1/p_j finite. Put
b(n)=(1_{p_j divides n})_j and let β be its independent Bernoulli law in
the Haar model, with success probabilities 1/p_j. Both the ordinary
integer n≥1 and the Haar model have finite support almost surely
(in the former case always; in the latter by the union bound on tails).

For any set E of finite-support bit addresses, write B_E={n:b(n)∈E}.
Every such E is measurable, since the set of finite subsets of N is countable.
Put P_k=∏_(j≤k) p_j. Then
```
| |B_E∩[1,X]|/floor(X) − β(E) |
 ≤ P_k/floor(X) + 2 Σ_(j>k) 1/p_j       (X≥1).
```
Indeed, couple each full address to its first k bits with zero tail.
In the integer law the event that this changes the address has probability
at most Σ_(j>k) floor(floor(X)/p_j)/floor(X)≤Σ_(j>k)1/p_j.
A prime larger than X cannot divide a positive integer up to X.
The Haar error has the same bound. On the first k bits the uniform
integer law of n mod P_k differs in total variation from uniform residues
by at most P_k/floor(X), and CRT converts the latter law to the independent
Bernoulli bits. This proves the inequality uniformly in E.

Thus **every** sparse divisibility-pattern selector, even a nonmonotone
one with infinitely many coordinates, has ordinary density equal to its
Haar value. No pointwise claim about arbitrary infinite profinite fibers
is being made. The proof would not automatically work for arbitrary
prime residue labels: a prime bigger than X may have a small positive
representative other than zero.

## Realize any open selector as a saturated activated union

Take an open set O of the full bit product (and use its restriction to
finite-support addresses in the preceding theorem). Write it as a
countable union of finite cylinders, with both required ones and required
zeros allowed. A finite cylinder is a finite union of exact congruences
n≡a mod q_0, where q_0 is the product of its participating carrier primes:
for a required zero choose any nonzero residue. Use each such congruence
as one gate.

For each gate choose infinitely many increasing positive anchors e≡a mod q_0.
For every anchor choose a disjoint fresh finite block R_e of private primes
r>e outside the carrier, with Σ_(r∈R_e)1/r≥1. All carrier primes together
have finite reciprocal sum, and each prior block is finite at the step
where the next block is chosen, so the divergent prime reciprocal sum
provides each block. For that anchor use rules
```
n ≡ e mod q_0 r,   activated only once n reaches q_0 r,
for r∈R_e.
```
The labels are canonical since e<r≤q_0r, and the moduli are all distinct:
each has exactly one prime outside the carrier and it is fresh. The
activated union U is contained in B_O as an actual integer set.

In Haar measure reveal all carrier prime coordinates. On any address in O,
at least one exact congruence gate matches. Its infinitely many private
blocks are independent even after conditioning; each misses with
probability at most e^(−1). Thus the Haar union of original rules covers
almost all of B_O and nothing outside. Finite original subunions are periodic
up to their finite activation errors and their measures increase to β(O).
This gives lower natural density ≥β(O). The containing carrier's exact
ordinary density proves the upper bound as well:
```
d_natural(U)=β(O).
```

For instance, take carrier prime 2 and a sparse list of odd carrier primes
p_j, and let O say “2 does not divide n, but at least one p_j divides n.”
The resulting activated union has natural density
(1/2)(1−∏_j(1−1/p_j)), although the selector is not upward closed.
For every finite modulus M, the fiber n≡1 mod M has infinitely many
matching-anchor groups at some p_j not dividing M, with conditional
footprint bounded below by a positive constant for each such group.
Yet that fiber has positive probability of no carrier p_j dividing at
all (using the same tail product). Hence the earlier finite-core
summability-or-fullness shortcut still fails on this signed example.

This provides exact carriers for a flexible sparse family. The unresolved
issue for arbitrary labels remains finding comparably tight arithmetic
carriers, where a large prime can hit before its first full period.
