# The cost of excluding small global indices in a four-chart comparison

Use [Littlewood's four-plane transporter](https://github.com/eliottcassidy2000/math/blob/e0d57a9f3f3652dd508814a7bdc6f7d4b59bfc0e/research/project11_four_flag_local_global_index_gap_20261215.md). A common integral comparison of all four planes for p=5,q=13 has determinant on its two-dimensional factor 5u²+13v², and ambient index (5u²+13v²)². Each specified completed place must see a unit. What is the least number of such places needed to force ambient index >B²? This is a resource price for insisting on simultaneous local unit conditions, not a height bound for an arbitrary source witness.

**Result for Q(√−65).** Let P_A(B) be the exact number of rational primes ≤B represented by 5u²+13v². Then the optimal number of distinct rational places is
```
P_A(B) + (3/8 + o(1)) Li(√B).
```
The second-order coefficient comes from a disjoint pair of edges on four ideal-class types. One cannot get this price from the density of primes represented by the form alone. Every individual modulus exponent bigger than one is redundant for this unit test.

## From an integral comparison to a rational-prime cut

In a fixed imaginary quadratic field with nonprincipal class A, the positive attainable equivariant indices on the rank-two module are norms of integral ideals of class A (take A=[I][J]⁻¹ in the notation of the transporter). Querying a rational prime means forbidding it as a divisor of that norm. Each rational prime norm of a class-A ideal up to B is mandatory. This is an **exact** first term P_A(B), including ramified representatives where applicable.

For degrees one away from ramification, the rational labels are inverse class pairs i={c,−c}. By [Chebotarev in the Hilbert class field](https://websites.math.leidenuniv.nl/algebra/chebotarev.pdf#page=9) their rational prime counts are (δ_i+o(1))Li(x), where δ_i is |i|/(2h) and h is the class number. Remove the target pair {A,−A}. Join two remaining types by an edge when some representatives sum to A; a loop means a same-type product is possible. The asymptotic residual cost is
```
(κ + o(1)) Li(√B),
κ = min Σ_i δ_i s_i    subject to s_i s_j ≥ 1 on every edge
                        (loops impose s_i ≥ 1).
```
Only incident types occur in this minimization. In logarithmic coordinates this is a convex optimization with linear constraints and a sum of exponentials as objective. It keeps which classes can complete each other, not only the class count.

**Upper bound.** In addition to all mandatory primes, forbid the finitely many ramified primes and every prime ≤B^(1/3). A surviving norm ≤B cannot have three prime-ideal factors, counting multiplicity. A single inert factor has principal class and hence cannot be the target; if paired with any other surviving factor its norm already exceeds B. Thus only two split factors remain. Buying all primes of their active types through s_i√B breaks every compatible pair, since the retained product would exceed B. Repetition at one rational prime is exactly the loop test. The B^(1/3) expenditure is negligible at the stated scale.

**Lower bound.** For each active type let m_i be its least unqueried unramified prime. The queries had to buy every smaller one of that type. Each edge forces m_i m_j>B, since one can take prime ideals of the two prescribed orientations; on a loop a repeated prime ideal is permitted. The upper construction shows an optimum buys only O(Li(√B)) extra primes. Positive densities then imply m_i=O(√B) for every active type, and the edge conditions give m_i≫√B as well. The prime count asymptotics apply uniformly on this fixed compact rescaled interval, so with s_i=m_i/√B the lower bound is (κ+o(1))Li(√B). Nothing about which of two compatible unit *choices* was used at an isolated prime removes this obstruction to a common integral comparison.

## The coefficient 3/8 and the exact zero-premium cases

The eight reduced forms of discriminant −260 are
```
(1,0,65), (2,2,33), (3,−2,22), (3,2,22),
(5,0,13), (6,−2,11), (6,2,11), (9,8,9).
```
Let g be the class of (3,2,22), and A the ramified class of (5,0,13). Squaring g lifts the middle coefficient to 8 modulo 18 and gives (9,8,9), so g has order four. A is a different nontrivial involution, giving class group C4×C2 on g,A. The two active edges are
```
{2g} ↔ {2g+A},       {g,−g} ↔ {g+A,−g+A}.
```
Their endpoint densities are respectively 1/16 and 1/8, equal within each edge. Both optima occur at s=1 by AM–GM; κ=2/16+2/8=3/8. The principal type is isolated. In particular the displayed second term uses **exact** P_A(B), not its Chebotarev asymptotic, whose error need not be smaller than the second term.

If the compatibility graph is empty, the complement of {A,−A} is closed under addition (it is closed under inversion and contains zero), hence is a subgroup. Every ideal of class A then contains a prime factor of target type. Thus P_A(B) alone is exactly sufficient at *every* B, even for products of three or more factors. For a nonprincipal A this happens precisely in class groups C2, C3, or C4 with A a generator in the last case: the subgroup sizes must be h−1 or h−2 dividing h. Conversely these three possibilities give the stated subgroup. Every other class has strictly positive second-order coefficient.

## Meaning for index and height

For the four-plane example the mandatory density is 1/16. With a budget of k freely chosen local primes, the largest asymptotic determinant threshold that can be forced is 16k log k·(1+o(1)); the ambient index threshold is its square. This quantifies why a bounded number of excellent local reports cannot bound the global section's cost. If instead one forbids every prime ≤X, the best surviving determinant for large X is the first represented prime above X: that prime is (1+o(1))X, while every surviving composite exceeds X². A common archimedean frame norm still needs its own control.

[Finite exact replay](https://github.com/eliottcassidy2000/math/blob/e5530ab359a528a8c7e211f06e458ec3fca59804/04-computation/project11-four-flag-minimum-local-prime-bank.js) enumerates the norm form, removes mandatory prime supports, and solves the residual hitting set by branching on a smallest surviving support. For B=100,500,2000,10000,40000 the exact total budgets are respectively 5,11,27,86,283. This is a calculated local-to-global obstruction for the marked model, not a new premise in the released proofs.
