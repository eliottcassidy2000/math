# Exact maximum singular-series boost of the fixed span-106 windows

Keep Neményi's [two certified span-106 window shapes](https://github.com/eliottcassidy2000/math/blob/15c4218032f321b151275cad5f56ed1b783d4004/research/gilbreath-actual-consecutive-span-106-optimum.md) fixed, but allow their separation to increase. Their half-coordinate offset sets are
```
A = {0,2,6,11,20,23},  B = {0,2,6,15,20,23}.
```
For an integer start displacement h≥24, let C(h) be the joint singular series divided by the product of the individual series, excluding the common factor at 2. It is the product of Weil's [fixed-window local factors](https://github.com/eliottcassidy2000/math/blob/382b7b17664a7b2b73ab5e419a7c1608660f1133/research/gilbreath-fixed-window-shift-singular-series-energy.md):
```
C_p(h) = p(p-a_p-b_p+c_p(h)) / ((p-a_p)(p-b_p)),
c_p(h) = | (A mod p) ∩ (B+h mod p) |.
```
Here a_p,b_p are the respective residue counts and C(h)=0 if a small prime forbids the union. In contrast to the mean-one law, the exact extreme is
```
max_(24≤h≤H) C(h)  ~  K (log log H)^5,
K = (2 exp(gamma))^5 ∏_(p odd) (1-1/p)^5 C_p(0).
```
The convergent Euler product is positive; truncating it at 200000 gives approximately 342.602. The formal local use of h=0 does not identify or reuse any actual site: the realizing shifts are large positive primorials. The physical span is 2(h+23), which gives the same asymptotic. Including the factor at 2 doubles K.

## The common maximizing residue

Over the integers, the 36 ordered cross differences occupy 29 distinct levels: 25 singletons, three doubles (−9, −4, 5), and the unique level 0 of multiplicity five. For primes p≥47 these differences remain distinct as *levels* and neither shore has collisions within itself. At residue 0 the local maximum is therefore c_p(0)=5, giving C_p(0)=(1−7/p)/(1−6/p)^2. Direct modular reduction gives the complete remaining table:
```
p    a_p b_p   max c_p   maximizing residues
3     2   2       2       0
5     4   4       4       0
7     4   4       3       0,5
11    5   6       5       0
13    6   5       5       0
17    5   5       4       0
19    6   6       5       0
23    5   5       4       0
29    6   6       5       0
31    6   6       5       0
37    6   6       5       0
41    6   6       5       0
43    6   6       5       0
```
Every prime can thus be maximized by the same residue, although the allowed integer shift must be nonzero and must separate the windows. For reproduction, reduce A,B separately to sets and for each h=0,…,p−1 count b in the reduced B for which (b+h) mod p belongs to the reduced A. In particular every finite odd wheel is maximized by its primorial, with no CRT search. All the small-prime maxima are positive.

## Exact asymptotic, including the tail uniformly in the shift

Write D=A−B for the set of distinct differences. For h≥24, Q(h)=∏_(d∈D)(h−d) is nonzero, with log Q(h)=O(log H) when h≤H. For p≥47,
`log C_p(h)=c_p(h)/p+O(1/p²)` uniformly and c_p(h)=0 unless p divides Q(h). Thus, with X=log H, the absolute log contribution from p>X is at most
```
O(∑_(p>X) 1/p² + # {p>X : p divides Q(h)}/X)
 = O(1/log log H).
```
This remains a uniform tail bound whenever the small-prime product is nonzero. The upper bound follows by maximizing each p≤X and using Mertens' product theorem; log X = log log H. For the lower bound take h to be the product of odd primes up to Y=c log H, with a fixed sufficiently small c>0. Chebyshev's upper bound for the prime logarithm sum ensures 24≤h≤H eventually. Every p≤Y is maximized, the same tail estimate applies with Y in place of X, and log Y/log X→1. Finally, multiplying C_p(0) by (1−1/p)^5 leaves 1+O(p^−2) for p≥47, giving the claimed positive constant.

The bound also describes near-maximizers. Along any sequence with 24≤h≤H and H growing, attaining the stated constant is equivalent to eventually maximizing each fixed odd prime and having
`Σ_(47≤p≤log H) (5−c_p(h))/p → 0`.
To see this, take the nonnegative log loss from each local maximum. For p≥47 it is bounded above and below by positive constant multiples of (5−c_p(h))/p, by the derivative of log(p−12+c) for 0≤c≤5. Each of the finitely many smaller primes has a discrete nonnegative loss, possibly infinite. This proves both directions together with the uniform tail estimate.

## What the constrained shapes buy, and what they don't

Ramanujan's [partition polytope](https://github.com/eliottcassidy2000/math/blob/80e93dd1f2fb5972a7f01321fccc69c779d9f2c3/research/ramanujan-gilbreath-wheel-collision-partition-polytope.md) allows free ports. For these two frozen shores, the cross-collision profile instead lies in the convex hull of the 29 labeled difference levels plus the empty level, if weighted by 1/p and divided by log log log H. The upper bound is the same difference-product argument. For the converse assign the primes starting at 47 to packets by reciprocal mass, take h≡d on a packet with level d, or a residue outside D for the empty level, and use h≡0 at the smaller primes. Lift h into the interval from the odd primorial to twice that primorial. Chebyshev bounds give log log log H = log log Y+o(1) with H twice this primorial. The three double levels contribute their two pair coordinates *jointly*; a single member of the five-pair level cannot be programmed alone at a good prime. This is the precise information lost by keeping only c_p(h).

The Pascal cap asymptotics and slack responses govern how one constructs an input bank, not the subsequent local prime density of a rigid pair. The designated-ray work likewise motivates asking for one maximizer rather than recovering every label, but coefficient height is not the arithmetic displacement here. Historical draws used in choosing the test:
- [June Vieta/aliquot carriers](https://github.com/eliottcassidy2000/math/blob/8f7e73b7589c84362992545318c6defb6c48db57/05-knowledge/hypotheses/HYP-2220-vieta-perfect-aliquot-carriers.md): a pair-count can preserve an exact polynomial invariant without preserving the witnesses; here the labeled difference level must precede taking its size.
- [October tournament chirotopes and friezes](https://github.com/eliottcassidy2000/math/blob/096df1601dbeb58f09e5453c0204d38eb822a64b/01-canon/theorems/THM-4602-tournaments-as-chirotopes-pfaffian-criterion-and-legendre-frieze-strips.md): a common frame imposes relations among local reads; the same h, not independent pair bits, is the relevant frame. A signed Pfaffian is not an overlap count.
- [Alexander/tournament move fibres](https://github.com/eliottcassidy2000/math/blob/5055937d4b8be779b2e6e3b1b0d07e213e20ceef/research/alexander_horned_sphere_and_tournament_move_fibres_20261213.md) and the atlas's fixed-fiber ledger and joint switch legality: retaining the printed report is weaker than retaining the permissible moves. Here freezing the shape removes the free-port moves; no topology of primes follows.

This theorem neither supplies consecutive-prime witnesses at the extremizing separations nor addresses the leading column of Gilbreath's conjecture. The span-106 occurrence remains the separate certified interior example.
