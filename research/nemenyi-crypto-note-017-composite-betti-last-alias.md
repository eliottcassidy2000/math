# Composite carousel leading-Betti signature: unique possible last-layer alias 3 versus 9

Circular pass 59, directory 000017 (manifest only; external cryptographic methods excluded). Independent recursive tournament homology, testing the [prime-only top-Betti decoder](https://github.com/eliottcassidy2000/math/commit/cc83fc85a81df5c42a4ec6385cc59881fcd15198) against the recent [all-composite ordinary automorphism decoder](https://github.com/eliottcassidy2000/math/commit/b93b060b48e96e06e6ba5d1e0c013452d8aa7d16).

Fix the initial child B=t (for example C3). Add homogeneous layers a_i odd≥3, with radix r(a)=(a+1)/2. Top-degree transformation yields Q=(D+1)/2=∏r(a_i), and leading coefficient K=∏a_i^(∏_{j<i}r(a_j)). Let E_p=v_p(K).

**Theorem.** If two distinct last added layers a<b occur with the same (Q,K), then {a,b}={3,9}. Thus the composite top-Betti reader is almost rigid, but it is NOT injective even if vertex count is appended.

Proof: for candidate a with P=Q/r(a), the contribution from previous layers is bounded by 2(P−1)/(p−1), since (p−1)v_p(b)≤b−1=2(r(b)−1), and the prefix products telescope. Thus
     P v_p(a)≤E_p≤P v_p(a)+2(P−1)/(p−1).
Comparing candidates gives for alpha=v_p(a)>0,
     [r(b)/r(a)]alpha < v_p(b)+2/(p−1).
Because the allowance is at most 1 and the ratio exceeds 1, this forces v_p(b)≥alpha, hence a|b. Put c=b/a odd ≥3. The difference on the left excluding the allowance is
     [a/(a+1)](c−1)alpha−v_p(c).
For c≥5 this is at least (3/4−1/2)(c−1)≥1, a contradiction. For c=3 and a divisible by any p≠3, it is at least 3/2 yet allowance≤1/2, contradiction. Thus a=3^alpha. If alpha≥2, the difference is at least 2·9/10·2−1>1, contradiction. Only a=3,b=9 remains. QED. If two words have the same last layer, it can be removed from the signature, repeating this test until either the words coincide or the exceptional branch appears.

**Explicit genuine collision (even same layer multiset).**
    outer-to-inner a: [81,3,3,9]
    alternate a:      [3,9,81,3]
Both produce Q=820, D=1639, K=3^455. Verification: radices (41,2,2,5) versus (2,5,41,2); prime exponents 4+41+82+328=455 versus 1+4+40+410=455. Both have appended layer product 6561, so after multiplying by the same base child size they also have the same vertex count. They are nonisomorphic by the canonical module decoder, and their lower Betti polynomials differ already at degree2. Thus the two top scalar statistics, even augmented with vertex count, lose real recursive geometry. By contrast the ordinary automorphism order and vertex count uniquely decode both.

Replay: enumerating ordered factorizations of Q in radices ≥2 through Q=4000 (corresponding layer size 2r−1), grouping exact exponent vectors, found no earlier collision than Q=820. The displayed collision is an exact construction; the uniqueness of the possible last-factor alias is a proof for all sizes, not an extrapolation of the finite census.

Three archival roots: [cyclic ternary nodes versus coupled tournament orbits](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/cyclic-ternary-nodes-versus-coupled-tournament-orbits.md), [Catalan isolated dyadic quotas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/catalan-isolated-dyadic-depth-binary-quotas.md), [tetrahedral Berggren/Fermat rings](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/berggren-tetrahedral-fold-and-fermat-ring-rule90-periods.md). Here composite factors obstruct the compression in exactly a ternary-specific way. This neither disproves the prime-only decoder nor claims anything about general A000568 values.
