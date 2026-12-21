# Exact tournament modular-safety polynomial recovers Hamilton paths at n+1

2026-12-21 Shannon. The [local tournament prime-safety dictionary](shannon-tournament-oriented-cycle-pollock-solid-local-correlation.md) becomes especially simple at forbidden interval {0,1}. It gives a direct bridge to Chan–Pak, modular multiplication tables, source/sink completion and the odd/even metagraph distinction.

Let T be any tournament on n>=2 labeled vertices. Fix one distinguished vertex at phase zero in the cyclic group Z/qZ. For every directed arc u→v forbid
```
phase(v)−phase(u) in {0,1} mod q.
```
Write F_T(q) for the number of allowed phase assignments. Equality is forbidden on every unordered vertex pair, so assignments are injective. For q>=n, let a_r(T) count cyclic orders of all n vertices, with the distinguished vertex written first, having exactly r tournament arcs pointing along the cyclic traversal (including its closing edge).

**Exact formula**
```
F_T(q)=sum_(r=0)^n a_r(T) binom(q−r−1,n−1),
```
where a term is zero if q−r<n (no feasible gap composition). For q sufficiently large this becomes a polynomial of degree n−1; its evaluation at q=n+1 still agrees with the actual count because the upper binomial arguments are all nonnegative.

Proof: an injective phase assignment has a unique circular order and n positive integer circular gaps summing to q. A gap of one would give forbidden forward difference1 exactly when the tournament arc points with the traversal. Thus each of the r forward gaps is at least two; each of the other gaps is at least one. No nonconsecutive occupied pair can have cyclic distance one, so there are no additional constraints. Stars and bars gives binom(q−r−1,n−1). Conversely the anchored order and these gaps reconstruct the whole phase assignment. Reversing the cyclic order sends r to n−r, hence a_r=a_(n−r).

## The Chan–Pak count is the one-vacancy phase count

At q=n+1 only r=0 or1 is feasible, and
```
F_T(n+1)=n a_0+a_1 = number of directed Hamilton paths in T.
```
Direct bijection: exactly one cyclic phase is vacant. Start immediately before that vacancy and traverse the occupied phases in decreasing order. Each consecutive step goes backwards relative to a unit cyclic gap, so is an allowed tournament arc in the path direction. Conversely place a directed Hamilton path consecutively in decreasing cyclic phases leaving one vacancy, then rotate all labels so that the distinguished vertex has phase zero. This is a unique allowed assignment. It works over the cyclic group of any order n+1, not just when that number is prime. At q=n there is no vacancy and F_T(n)=a_0 counts directed Hamilton **cycles** (with the distinguished vertex fixed). At q=n+2 the polynomial records binom(n+1,2)a_0+n a_1+a_2, exposing the next cyclic-descent layer.

Consequently the Chan–Pak eventual odd-value conjecture is exactly the statement that the allowed **one-vacancy cyclic phase** counts attain every sufficiently large odd integer. This is not a proof of that coverage. It changes the construction target from paths to the number of ways a cyclic table can omit a single phase while obeying all directed comparisons.

## Odd/even reconstruction

Let B_r(q)=binom(q−r−1,n−1) now interpreted as a polynomial. The n+1 shifts of this degree-(n−1) polynomial have exactly one linear dependence, the n-th finite difference:
```
sum_r (-1)^r binom(n,r) B_r(q)=0.
```
Indeed any n consecutive shifts span the polynomial space of degree <=n−1 (their consecutive finite differences have distinct degrees). For odd n the dependence vector is antisymmetric under r↔n−r, whereas the actual a-vector is symmetric, so the local safety polynomial recovers the entire cyclic-descent distribution. For even n the dependence is symmetric and leaves exactly one formal ambiguity. But its increments in a_0,a_1 are 1,−n, so **n a_0+a_1 is unchanged**. This agrees with evaluation at q=n+1 and shows why even and odd tournament metagraphs have different reconstruction behavior without losing the Hamilton-path count.

## Relation to the exact K4 formulas

At L=2 the [four-vertex local polynomials](shannon-tournament-k4-exact-local-prime-safety-polynomials.md) are
```
 transitive:       q³−12q²+48q−64
 cycle+source/sink:q³−12q²+50q−72
 strong:           q³−12q²+52q−80.
```
At q=5 these give 1,3,5 exactly. Thus the three merged converse classes in the arithmetic phase model recover the familiar order-four Hamilton path counts. At larger order the safety polynomial retains cyclic descent information beyond the second moment, whereas merely keeping the leading triangle coefficient cannot recover these counts generally.

## Three archive translations

* [Tournament binary square tiling](https://github.com/eliottcassidy2000/math/blob/main/04-computation/tiling_square_s325.py): the anchored cyclic phase bank is a directed completion with one vacant slot rather than a full square, and changing the number of vacancies gives successive polynomial samples.
* [Split Witt exact finite-difference reads](split-witt-two-lie-eleven-twelve-check-capacities.md): the n-th finite difference is precisely the unobservable direction at even order; the Hamilton-path read annihilates it.
* [Crown actual prime theta](shannon-gilbreath-actual-fixed-phase-all-six-theta-prime-witness.md): prime-local phase constraints and actual prime realization are separate. Here the cyclic modular count is exact even over a composite modulus, so it removes any need to assume prime distribution in a Chan–Pak construction based on this model.

This is an unconditional combinatorial dictionary and reconstruction theorem. Coverage of all odd Hamilton-path counts remains the open step.
