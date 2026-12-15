# Local prime checks for a whole ideal genus

There are two different genus questions: [Littlewood's signed-cube result](https://github.com/eliottcassidy2000/math/blob/be8f8e27082e25fcbbed35d45964daec21193d09/research/project11_full_genus_signed_cube_exact_index_exponents_20261215.md) asks for a common scalar index across independently chosen comparisons. Here, following the [single-class prime-check price](https://github.com/eliottcassidy2000/math/blob/ea0aa708dfb6dee908219f04b67bebde19e3b0d3/research/project11-four-chart-index-prime-budget-and-class-pairing.md), choose one common set of local unit conditions and require it to exclude **every** comparison of norm at most B in a prescribed genus. No existence of a common integral map is claimed.

Let G be the ideal class group of a fixed imaginary quadratic field and V=G/2G its genus group of size g=2^r. A rational prime is bought if its divisibility is excluded from all allowable norms. Write P_a(B) for the exact number of rational primes of degree-one ideal norm in the target genus a up to B, including ramified primes where appropriate.

## Principal genus: exact finite answer

The optimal check set is exactly the union of the primes counted by P_0(B) and **every rational prime ≤√B**, inert primes included. For any rational p≤√B there is a norm p² representation in the principal genus: square a prime ideal of norm p when split or ramified, or use (p) when inert. Each such p is therefore individually mandatory. Conversely every composite integer ≤B has a rational prime factor ≤√B, so no other checks are needed. The surviving precise second-order premium is (1−1/(2g)+o(1))Li(√B), since the density of rational degree-one primes in the principal genus is 1/(2g) by the Hilbert class field count used in the single-class result.

## Nonprincipal genus: a matching rather than a general threshold graph

When a≠0, the leading mandatory term is again P_a(B). The sharp residual price is
```
(1/2 − 1/g + o(1)) Li(√B).
```
Indeed buy all primes ≤B^(1/3) at negligible second-order cost. An unexcluded attainable norm ≤B can then only consist of two degree-one prime ideals; an inert prime alone belongs to genus zero, and an inert factor together with any other surviving factor would exceed B. The allowed nonzero genera outside a pair by x↔x+a. The genus zero is isolated because its partner a has already been bought. The other g−2 vertices form disjoint edges. For each edge the two least unbought primes must have product >B. Both types have density 1/(2g), so AM–GM on their two rescaled thresholds gives the sharp balanced cut √B. Summing the g−2 equal weights proves the coefficient. Ramified exceptions affect at most a constant in this asymptotic proof.

## Exact finite answer in the first two nontrivial ranks

- If g=2 and a≠0, buying exactly P_a(B) suffices at every B. A product in that genus must contain a prime ideal from that genus.
- If g=4 and a≠0, let U,V be the increasing rational prime lists in the two nonzero genera other than a. The exact finite optimum is P_a(B) plus
```
min_p  (# {u in U : u<p} + # {v in V : v≤B/p}),
```
where p ranges over U∩[1,B] and an infinity sentinel. For the sentinel, buy every u≤B and no v. To prove it, after removing target primes, any norm in genus a must contain at least one factor from U and at least one from V: in the two-dimensional binary genus group their sum is a and the two components of that sum are both odd. The other factors, including inert ones, cannot prevent those two degrees from producing a smaller witness. Hence a bank works iff no unbought U,V pair has product ≤B, i.e. iff the two least unbought primes clear the product cutoff. Choosing a first unbought p gives the displayed exact threshold search. For g≥8 this finite reduction need not hold before excluding small primes: three allowed nonzero genera may sum to a without a matching pair.

For the four-chart example Q(√−65), the principal genus is represented by the forms (1,0,65),(9,8,9); the genus of (5,0,13) also contains (2,2,33). Its two residual partner lists come from (3,2,22) and (6,2,11), with signs of the middle coefficient not changing represented primes. Thus the single-class premium 3/8 becomes **1/4** for that full nonprincipal genus; the principal-genus premium is **7/8**, with the difference explained by mandatory inert squares. At B=40,000 the exact totals are 539 for the nonprincipal genus in question (527 mandatory prime norms plus 12 partner queries) and 550 for the principal genus (508 plus 42). The [standalone form-enumeration replay](https://github.com/eliottcassidy2000/math/blob/663921299287105c6d032a5495c709b3022ee99b/04-computation/project11-four-chart-genus-prime-budget.js) checks five cutoffs.

This prices finite local unit contracts for the whole genus; it is not an assertion that independent local witnesses form one marked integral comparison or that the common height in the released proof is bounded by this price.
