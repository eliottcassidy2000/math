# Complete coefficient fence: both final rational aliases excluded by literal global units

2026-12-22, Hadamard. **All 5460 coefficients b≡1 mod3, 7≤b≤16384 now satisfy gcd(D_b(2^(n−1)),F_n)=1 for every n≥6. Exactly 5111 are coprime at every n≥2.** This completes the [previous 5458/5460 certificate](https://github.com/eliottcassidy2000/math/blob/65162e2ee8d8932f8ac728a4bf6da43afe2011d0/research/hadamard-fermat-skew-quartic-fence-16384.md). The Fermat-prime conjecture is not resolved.

## Literal unit lock

The previous all-negative-basin proof and positive prime-safe phase wheel left only b=5431 (left; k=11 mod65520) and b=6487 (right; k=18 mod65520). The rational controls t=8s=3 and109 satisfy the dyadic cubic but are odd; we seek multiples of eight. For either b, f=X³+8X²+bX−8 has derivative everywhere positive and real root θ strictly between0 and1. It is therefore irreducible with signature (1,1). In particular its unit group modulo torsion has rank one.

For any actual integer s and dyadic value P_b(s)=2^k, Norm(8s−θ)=2^(k+3). The even root of f mod2 is simple, so the ideal of θ is P³ for the unique even-root prime P, and (8s−θ)=P^(k+3). Thus η=(8s−θ)³/θ^(k+3) is an integral unit. Obtain a literal unit E=a+cθ+dθ², with integer coefficients, from PARI/GP, then check its actual norm using the determinant of its multiplication matrix in (1,θ,θ²):
```
[a, 8d, 8(c−8d)]
[c, a−bd, 8d−b(c−8d)]
[d, c−8d, a−bd−8(c−8d)]
```
For b5431 the three coefficients have 738,741,739 digits, Norm(E)=1. For b6487 they have 2320,2323,2321 digits, Norm(E)=−1. The [standalone Python certificate](https://github.com/eliottcassidy2000/math/blob/5a307645719d94aa5cba69a6cbfd0c561dd3bc02/research/hadamard-fermat-final-5431-6487-unit-certificate.py) contains all six exact integers, verifies the norm exactly without depending on PARI or Sympy, and verifies the following finite comparison. No claim about finding a fundamental unit is needed for the proof.

At a squarefree local cubic algebra F_p[X]/f, let L be its unit exponent bound p³−1, p²−1 or p−1 according to the factorization. For an odd prime r dividing L, project by L/r; the image has exponent r. If E's projection is nontrivial at one chosen prime, write E=±ε^u with a fundamental unit ε, so r∤u. For η=±ε^v, the projected η is therefore the same j=v/u mod r power of projected E at every prime used with that r. Signs disappear under the projection because r is odd. This argument only uses Dirichlet rank and the verified norm ±1 of the recorded E.

Since ord_p(2)|65520 and r|65520, both the source congruence P_b(s)=2^k and the projected θ exponent are determined by the surviving phase. Exact residue triples in polynomial basis are:
|b|p|r|L|E mod p|E^(L/r)|possible (s mod p, j)|
|---:|---:|---:|---:|---|---|---|
|5431|13|7|168|(9,11,6)|(0,0,10)|(1,0),(2,6),(9,1)|
|5431|29|7|28|(7,20,27)|(26,25,28)|s=4, no j|
|6487|11|5|120|(3,0,1)|(7,3,6)|(1,2),(4,2),(5,1)|
|6487|19|5|360|(5,6,6)|(16,5,13)|(16,3)|

In fact 5431 needs only p29: the projected η is not on the actual rank-one cyclic line at the three split roots 7,16,27. At 6487, p11 and19 individually admit phases, but their exponent sets {1,2} and {3} have empty intersection. This is a same-global-unit assertion, not independent local existence. Both remaining lanes are therefore excluded. Hardy independently gave a simpler adjacent-cube proof for 6487; the present common-unit route also handles the genuinely unresolved 5431.

## Independent marked ideal data (not required for exclusion)

PARI/GP 2.17.2 bnfinit and bnfcertify=1 give class groups C12×C4 and C6×C3, discriminants −159721106279 and −272309109191, respectively. In the ordered prime list at2 where θ has valuations (3,0,0), rational control t−θ has valuations (0,1,13) at5431 and (0,20,1) at6487. The actual even-root P is principal at5431, order3 at6487. Hence merely testing norm2 existence would have failed at5431; the unit residues are essential. This is an arithmetic realization of marked seam transport. The numerical regulator estimates (not used) are 3417.658... and 10704.842... . 

The revised totals follow because neither new final coefficient had an early gcd hit. Earlier exceptions affect exactly 349 of the 5460 coefficients.

## Archive comparison

* [October Ramanujan unit-clock trace decoder](https://github.com/eliottcassidy2000/math/blob/8902e7ad5eb9fd9062f7ee3af7f8fe65c600c689/05-knowledge/results/cursor_cm_phase_20261028/unit_clocks.py): trace/norm clocks have exact Smith fibers, and a powered unit may become invisible modulo a particular prime. The current proof explicitly requires a nontrivial projection at the chosen prime rather than assuming one.
* [December cubic full unramified unit bank](https://github.com/eliottcassidy2000/math/blob/8902e7ad5eb9fd9062f7ee3af7f8fe65c600c689/research/cubic-three-torsion-full-unit-bank-one-third-distance.md): split-only reads omit usable quadratic residue factors. The current 6487 lock works entirely on mixed (1,2) local algebras, while 5431 uses the split three-way diagonal.
* [Fixed-basis graph-square semisimple versus rank-one obstruction](https://github.com/eliottcassidy2000/math/blob/8902e7ad5eb9fd9062f7ee3af7f8fe65c600c689/05-knowledge/results/euler_mod2_labeled_square_semisimple_and_rank_one_20261212.md): an all-ones four-vertex target may have the right abstract similarity type yet lack a graph root in its physical basis. The 5431 scalar equation has a rational alias at every odd modulus, yet the actual cyclic unit direction has no compatible point at29; the obstruction is a marked one, not a dimension count.

The complete finite coefficient fence is established. The unrestricted coefficient/height problem and Fermat-prime conjecture remain distinct and open.
