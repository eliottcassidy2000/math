# A rotation cube needs only the square-root radius, and no less

The [dyadic angular Pollock bank](https://github.com/eliottcassidy2000/math/blob/5e3ca3a352b752b710ed370fc5709584c41ce658/research/heraclitus-pollock-dyadic-rotation-bank-square-root-log.md) clears a common denominator for every optional rotation. Instead multiply conjugates to pay for the whole binary cube at once. This divides the leading log-height by two and gives a sharp leading ladder cost for that family. It does not apply to fixed-slot interval constructions or arbitrary angular banks.

## Exact integral cost of a cube of choices

In the Eisenstein integer ring let g_j have norm one. For each split rational prime p pick one of the primes π above it and put e_j(p)=v_π(g_j); the conjugate valuation is −e_j(p), and nonsplit valuations vanish. Fix any nonempty allowed subset family A. Set s_I(p)=sum_(j in I)e_j(p). Then the minimum norm of a nonzero starting point z for which z∏_(j in I)g_j is integral for every I in A is
```
  ∏_p p^( max_(I in A) s_I(p) − min_(I in A) s_I(p) ).
```
For this minimum take v_π(z)=−min s_I and v_(πbar)(z)=max s_I. If the empty choice is not allowed the starting point itself need not be integral; if it must be integral, include the empty choice. Independent prime valuations are simultaneously attainable by unique factorization. For the full binary cube the exponent is exactly sum_j |e_j(p)|: positive generators can all be selected and negative ones all omitted, or the reverse. Thus reusing a split prime cannot lower the cost of the *whole cube*. It can lower the cost for a correlated subset family by narrowing its valuation range. This is the norm analogue of retaining a marked gcd/phase register before gluing, rather than comparing counts after the marks are forgotten.

For the specific g_j=(2^j+√−3)/(2^j−√−3), j=6,…,n+5, the numerator and conjugate are coprime in the ring: a common prime divides 2√−3, and their odd norm 4^j+3 is coprime to 3. Hence for the full cube the minimum norm is ∏(4^j+3). The explicit initial point is the product of all conjugate factors; a chosen bit swaps one factor to its conjugate. The common Euclidean radius D now satisfies
```
 log₂ D = n(n+11)/2 + O(1),
```
instead of n(n+11)+O(1) from the rational common denominator. The argument of the initial point can be moved into any fixed open safe sector, with a small margin for all rotations, by multiplication by one member of a fixed finite set of Eisenstein integers. Indeed directions of lattice points are dense, so compactness gives a finite direction net. This costs only a bounded extra factor in D. Radius need not be integral: writing the point as u+v√−3, the three shifts (2u,−u+3v,−u−3v) are integers even in the half-integer chart. An integer center B≥4D gives positive inputs. The first two moments are fixed and expanding the cubic gives a common constant plus D³cos(3θ).

## Sharp leading cost for this dyadic ladder

The angular range contains the fixed sixth-angle jump and stays in a sector where the cosine readout has derivative bounded away from zero. Thus W≈D³ and the same dyadic net argument gives g≤C D³ 2^(−n). Conversely, even if the initial angle is chosen differently, the three choices empty, {6}, {7} give W≥c D³ for all n≥2: the cyclic arc is shorter than one cosine period, its three phases are distinct, and no level of cosine contains three points in that period. Compactness gives c>0 independent of n. There are at most 2^n different outputs, so g≥W/(2^n−1).

Start from a fixed finite consecutive seed, and at every rung require the integer dilation d≥1 to satisfy d³g≤L, where L is the current length. The next length is L+d³W. Put x=log₂ L. The lower bounds on D and g imply x≥(3/2)n²−O(n), and a rung increases x by at most log₂(1+W/g)≤n. Thus √x increases by at most 1/√6+o(1) per rung. Conversely pick n=√(2x/3)−O(1), taking the constant sufficiently large to ensure W≤L. With d=floor((L/g)^(1/3)) the gain in x is at least n−O(1); the gain in √x is at least 1/√6−o(1). The final rung can be shortened with the smallest dilation reaching the target, as in the original proof. The total height is O(M^(1/3)), since the full rung lengths increase at least geometrically, W≈D³, and translations to separate the blocks cost a geometrically summable amount. Therefore this one-three-slot-bank-per-rung architecture has sharp leading count
```
  (3√6+o(1)) √(log₂ M) distinct positive tetrahedral summands.
```
This is sharp only for the specified dyadic generators, full subset cube, and overlap rule. It is neither a lower bound for arbitrary fixed-budget constructions nor a Pollock conjecture proof. The [fixed-moment capacity theorem](https://github.com/eliottcassidy2000/math/blob/5c940ef3dcb4f52cdf803f9d5ff4915980e4ffdc/research/weil-pollock-six-slot-cubic-capacity-and-prime-tape-loss.md) likewise separates a menu's size from its gaps. Another precise analogy is the [marked modular wedge](https://github.com/eliottcassidy2000/abstract-structures/blob/458f52ea27d27f6e8371b9407309e825eaf98dbf/abstract-concepts/wedge-frieze-cycle-return-gcd-certification.md): the rational comparison is cheap once each prime has been accounted for, but actual synchronized witnesses depend on the primewise spread, not merely the rank or number of responses. The construction does not bound actual prime-gap runs or build an absolute shtuka.
