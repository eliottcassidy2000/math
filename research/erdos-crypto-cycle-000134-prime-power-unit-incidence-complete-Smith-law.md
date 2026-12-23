# 000134 — prime-power unit incidence, exact binary/ternary/other-prime split

Cycle 201/223. Independent arithmetic. Dense sets are convenient, but actual wheel-admissible sites are UNIT classes, especially the exceptional binary and ternary shores. This session gives their complete local integer cokernel for every arity d≥3 and target sum s. Columns are unordered d-multisets of units with sum s modulo the prime power; repetitions are allowed.

## Primes ℓ≥5
For A=(Z/ℓ^e)^× density 1−1/ℓ≥4/5. The dense incidence theorem 129 applies even at d3. Thus with n=ℓ^e,
coker ≅ Z/g × Z/(dn/g), g=gcd(d,n,s).
This includes all targets and d≥3.

## Binary powers
Let n=2^e, m=2^(e−1). Every unit has form 1+2x with x∈Z/m. If s≢d mod2 there are no columns, so the cokernel is free Z^m. If compatible, let t=(s−d)/2 mod m. The whole high-digit alphabet is allowed and the relation is simply sum of d high digits=t. Thus coker ≅ Z/g × Z/(dm/g), g=gcd(d,m,t). The same presentation proof works for m=1 (single generator of order d).

## Ternary powers: actual missing count register
Let n=3^e, m=3^(e−1). Write units U_x=1+3x and V_y=2+3y. A d-tuple with j entries from V is possible precisely when 0≤j≤d and j≡s−d mod3, then the high-digit sum is t_j=(s−d−j)/3 mod m. Let J be that set of j.

If d=3 and s≡0, J={0,3}: the two residue shores never mix at all. The presentation splits into independent full-alphabet 3-tuple incidences:
for r=1,2, t_r=(s−3r)/3 mod m, g_r=gcd(3,m,t_r);
coker is direct sum over r of Z/g_r × Z/(3m/g_r).
Total finite order (3m)^2=n². These are literal two physical shores, not a single global ternary torsion.

In every other case J contains at least one mixed j∈(0,d). Comparing a U and a V with exchanged high-digit offsets g,−g is always possible: d−2 remaining high digits can complete any prescribed sum. Hence U_(x+g)−U_x=V_(y+g)−V_y for every x,y,g. This shared difference is additive (use consecutive shifts within either full alphabet). So U_x=u+xD, V_y=v+yD with mD=0. Every allowable j imposes exactly
(d−j)u+jv+t_j D=0.
Conversely these relations suffice on every incidence column, giving a complete presentation.

If J has a single mixed j, let b=gcd(d,j), g=gcd(b,m,t_j). The relation matrix on (u,v,D) has one free direction, first determinantal divisor g and second m b. Coker ≅ Z ⊕ Z/g × Z/(mb/g). Explicitly d3 with s nonzero mod3 gives Z⊕Z/m; d4 with j=2 (s≡0 mod3) gives Z⊕Z/(2m). The free direction comes from a fixed shore population, not a missing modular phase.

If J has at least two entries and a mixed entry, successive j differ by3; subtract their equations to get 3(v−u)=D. Write δ=v−u, G=u−δ. Then 3mδ=0 and dG+sδ=0. Also U_x=G+(1+3x)δ,V_y=G+(2+3y)δ. This is exactly the ordinary cyclic presentation Z/g × Z/(dn/g), g=gcd(d,n,s). In particular all d≥5 have this full torsion regime at 3, whereas d3 and d4 have genuine exceptions. No Smith computation of large matrices or assumption of independent residue flags is needed.

## Reading the 3→5 transition
At n=3^e, d3 target divisible by3 gives finite split shores; nondivisible target gives free rank1. At d4, target divisible by3 gives free rank1 from the fixed 2+2 occupancy; other targets mix at least two j and recover full torsion. At d5 all targets restore the single cyclic presentation. These are exact distinctions between parity of physical labels, number of children, and the nominal modulus.

The next natural task is gluing different prime powers: CRT local unit sets multiply, but the common tuple positions can retain mixed rectangular relations; local cokernels cannot simply be multiplied without checking the physical incidence pairing.

## Fresh roots
* [One-unit Smith likelihood law](../05-knowledge/results/shannon_one_unit_smith_determines_likelihood_law_20261212.md): the unit restriction can retain a named extra count beyond determinant.
* [Moore57 3-adic residual rank](./hadamard-moore57-matching-residual-binary-rank-3adic-factor-20261223.md): the transition from binary to ternary requires a distinct saturated register.
* [Project11 unit B chart](./project11-unit-B-chart-and-slack-height-detection.md): preserve which named slot is actually a unit rather than substituting an unrestricted residue chart.
* Shannon's composite-conductor independence and Hardy's lower-field checksum phenomena motivate isolating the true local exceptions before CRT gluing.
This is exact modular incidence, not an actual-prime adjacency or Andrica theorem.
