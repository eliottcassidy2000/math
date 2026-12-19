# Rule 90 on the marked Zeckendorf carry chambers

This extends [Kaczynski's growing wheel](https://github.com/eliottcassidy2000/math/blob/41687579f318080982e4c11b93888a40460c3c00/research/zeckendorf-dyadic-sandwich-growing-wheel-chamber-sieve.md), the [golden companion](https://github.com/eliottcassidy2000/math/blob/999bdb2143261fe24be08d259e186205524ac282/05-knowledge/results/zeckendorf_ferrers_three_carries_and_golden_norm_fibers_20261208.md), the [four-node opposite-edge coordinates](https://github.com/eliottcassidy2000/math/blob/af48d4a078d3554b81ff79ee1958d5eae6b6b1ac/research/hardy-tournament-score-solids-four-state-parity-quotient.md), and the [quartic Gilbreath parity detector](https://github.com/eliottcassidy2000/math/blob/7e9504dffc817b749d905856257317df9565d737/research/gilbreath-quartic-opposite-stencil-dyadic-fence.md).

## Exact jump count after cellular evolution

Write α=(sqrt(5)−1)/2, B(u)=floor(α(u+1)), E=B(u)−αu, and x=α−E={α(u+1)}. Put c_j(u)=B(2^j u)−2B(2^(j−1)u) for j≥1. The parity f_j(x) of this carry is exactly floor(α−2^j(α−x)) mod 2, by subtracting the integer 2^j B(u). It is periodic on the circle, with exactly 2^j jumps, at

    x = (k+(2^j−1)α)/2^j mod 1,   0≤k<2^j.

Fix an integer seed stride d≥1 and apply the one-sided XOR rule I+S, where S advances u by d (the usual Rule 90 light cone in parity-sublattice coordinates). At time t the active indices are the submasks of t, by expansion of (1+S)^t over F₂. The j-th output is the XOR of f_j(x+d m α) over these indices. All jump positions across j,m,k are distinct: a coincidence modulo 1 would match the irrational coefficients 1−2^(−j)−dm. Their fractional part fixes j, then their integer part fixes m; within (j,m), the rational coordinate fixes k. Exactly one output coordinate changes at a cut.

Consequently the joint K-channel evolving carry parity has exactly

    (2^(K+1)−2) · 2^popcount(t)

circular chambers, not necessarily that many distinct colors. At the fourth-power times t=(2^r)^4=16^r only the two endpoint copies remain, whereas the preceding time t−1 uses all t copies. The chamber count drops by a factor t/2. The same dichotomy holds at any power of two, including t=4^r; it does not assert this for arbitrary fourth powers.

Multiplying a difference of two cut positions by 2^K gives Aα+B with integer A,B and |A|≤2^K(1+dt), even after adding an integer to take the circular gap. If A=0 the nonzero rational separation is at least 2^(−K). Otherwise the quadratic norm estimate ||Aα||≥1/(3|A|) from the source applies. Every circular chamber therefore has length at least 1/(3·4^K(1+dt)). This is a lower bound, not a claim about the typical or smallest actual gap.

## A real consequence for the same-seed growing sieve

Keep the six original forms 2u±1,4u±1,8u±1, not separate forms at each site of the XOR stencil. If 4^K(1+dt)≤X^(1−ε) for fixed ε>0, every evolved chamber has X|J|≥X^ε/3. A wrapping chamber is at most two intervals. The source progression estimate and CRT still give total remainder O(D² log^6(2X)); choose D=X^(ε/4). Thus the source's dimension-six sieve gives uniformly

    #{X/2<u≤X, x(u)∈J, six forms sifted through z}
         = (1+o(1)) · (X/2)|J| V(z),  z=exp(sqrt(log X)).

Its small fixed-power lower-bound argument likewise applies with a sufficiently small exponent depending on ε. This gives genuinely growing automaton depths and simultaneously almost-prime flanks on every evolved chamber, but no prime assertion. The six linear forms remain those at the original seed.

## Tournament and Gilbreath dictionary, with the lost information named

Use the three disjoint opposite-edge pairs of labeled K₄ as three XOR registers; keep one edge in each pair fixed in a chosen orientation and use the other to store a carry bit. Apply the update to the three registers and re-encode. Along the phase circle each actual discontinuity changes one active edge. For larger K use consecutive three-channel blocks. This intertwines the update with a walk on *labeled marked* tournament tiles; forgetting the marks or passing to an isomorphism class need not preserve it.

For an integer row a, |a[i+1]−a[i]| mod 2 equals the same local XOR, so the parity triangle of a Zeckendorf carry row is literally the above automaton. The fourth-power sensor a[i]^4 mod 16 is exactly the input parity. On any Lucas support one can retain the sum of these fourth-power readings modulo 16, recovering the number of odd inputs modulo 16 rather than just its parity. In particular the two-endpoint stencil at fourth-power dyadic times distinguishes zero, one and two odd inputs, even though XOR identifies zero with two. This fourth-power count is a marked observation on the support, not a rule for the magnitude under absolute differences.

For Gilbreath, apply the XOR identity to the half-gap row of the odd primes (the abs-difference triangle there equals half of the corresponding prime-tail triangle after its first row). Nothing in this construction turns the golden carry row into consecutive prime half-gaps, gives their magnitude, or controls the distinguished left boundary seeded by 2. The missing input for a proof is a prime-specific integer estimate, not another parity encoding.

Replay: 524,880 computed chamber intervals across K≤6, t≤63, d in {1,2,5}; 17,454 sampled coordinate jumps and step-by-step XOR checks, and 161 quartic parity checks. Exact assertions rely on the irrational coefficient and integer parity proofs.
