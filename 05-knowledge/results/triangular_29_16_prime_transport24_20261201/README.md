# The same square gap 24, three sorts of return, and denominator-four dynamics

The [prime detour](../gamma99_first25_prime_detours_20261201/README.md) and the [rational three-cycle](../arithmetic_seams_20260921_dynamics.md) use the same literal square gap, 7²−5²=24. They do not use the same dynamical map. Tracking that difference leads to a full classification of affine rational preperiodic points for all centered monic quadratics with parameter of reduced denominator 16.

## 1. Three kinds of return

From 83 the prime rail root word (10,8,7,5,8,10) takes the sites 83,17,47,2,23,41,59 by the reflections R_j(x)=j²−x. Its composite is x↦x−24: the outer equal roots cancel in the alternating sum. There is no periodic integer point for that translation. Modulo m its exact period is m/gcd(m,24), so it is a fixed-point map mod 24 and makes a genuine two-cycle mod 48. In particular 83 and 59 differ mod 48 but agree mod 24. The quotient returns are not returns to the same prime sites.

For the actual rational quadratic x²−29/16, write the numerator a=4x. Its update is F(a)=(a²−29)/4, and the marked cycle is −7→5→−1→−7. For the ordered pair (−7,5) the *same* square gap gives
$$
F(-7)-F(5)=(49-25)/4=6.
$$
The prime word's middle maps instead take R₅R₇(x)=x−24. The contrast is division by four versus translation of the starting site. On the three unordered pairs of the rational cycle, the successive differences return to their original signed value: the slopes are the sums of the paired numerators divided by four, hence the multiset {−2,−1/2,1} and product 1. This recovers the order-return distinction in the [prior 3-versus-6 dynamics](../moore_square_trades_20261129/DYNAMICS.md), without claiming that the prime rail itself is a scalar six-cycle. The [Keller-fiber clock](../keller_escape_rational_three_cycle_20261130/README.md) uses the same three labels as its local dynamics; the Keller map itself does not rotate them.

## 2. Why ordinary integer quadratics cannot do this

If P belongs to Z[x], then P(u)−P(v) is divisible by u−v. On an integer periodic orbit of length greater than one, the successive nonzero differences therefore have equal absolute value: their absolute values divide cyclically. At the smallest orbit point its predecessor and successor must be the same (both lie that fixed distance above it). Thus **every integer periodic orbit of every polynomial with integer coefficients has length 1 or 2**.

For x²−z the integer fixed points exist exactly at z=n(n+1), n≥0, and are −n,n+1. The two-cycles exist exactly at z=n(n+1)+1, and are −n−1,n. Indeed subtracting the two equations for a two-cycle forces the sum −1. An integer parameter cannot support both types because their z values have opposite parity. The small checks are: z=0 has fixed 0 and 1; z=1 has 0↔−1 with no integer fixed point; z=2 has fixed −1 and 2, and 0→−2→2 (not a two-cycle); z=3 has −2↔1.

The marked {−1,−7,5} cycle lives on a different integral model: put a=2u+1. The map F becomes the integer-*valued* quadratic
$$
T_4(u)=\binom{u+1}{2}-4,
$$
with the exact integer cycle −4→2→−1→−4. Integer-valued does not mean integer-coefficient; in the difference formula the denominator two is what lets a step shrink as well as grow.

## 3. Full classification on the denominator-16 slice

Let f_C(x)=x²−C/16 with C odd. Any finite rational preperiodic point must have denominator **exactly four**: an odd denominator prime doubles its negative valuation at every step. At 2, valuations below −2 double downward; those above −2 immediately become −4 and then escape. For x=a/4 with odd a, the next valuation stays −2 only when a²−C≡4 mod 8, i.e. C≡5 mod 8. Otherwise no finite rational preperiodic orbit exists. In the surviving case put C=8k−3 and a=2u+1. The induced integer map is T_k(u)=binom(u+1,2)−k. For k<0 it sends all integers to positive integers and they thereafter increase strictly.

Let t_n=n(n+1)/2 for n≥0. For k≥0:
* Fixed points occur precisely for **k=t_n**, with odd numerators 1−2n and 2n+3.
* An exact two-cycle occurs precisely for **k=t_n+2**, with odd numerators 2n−1 and −2n−3. In u coordinates subtraction forces u+v=−3. The two families intersect only at k=3, since triangular numbers differing by two give (n−j)(n+j+1)=4.
* A three-cycle occurs only at **k=4**, and is exactly the above cycle. For any three different integer states u,v,w, the cyclic product of consecutive difference quotients forces (u+v+1)(v+w+1)(w+u+1)=8. The sum of the three factors is odd, so their absolute values must be 1,2,4: the other partitions (1,1,8) and (2,2,2) fail parity. Positive product leaves four sign patterns. They give the four sorted candidate triples (−1,1,2), (−4,−1,1), (−4,−1,2), (−4,1,2). Testing both orientations by k=binom(u+1,2)−next(u) leaves exactly (−4,−1,2) in reverse sorted order, at k=4.
* There are **no higher cycles on this slice**. For k≥7, put U=2+√(8k+1)>9, the positive fixed threshold in the odd numerator chart. Beyond |a|=U, a↦(a²−C)/4 escapes. If the next numerator also stays in the interval, then |a|≥√(U²−8U). The resulting interval for |a| has width strictly below six (square U−6 to check it). Thus at most three positive odd magnitudes can occur; a cycle cannot contain both signs of a magnitude, as their images coincide. The exact list for k≤6 is below.

To see that this also classifies tails, the negative of each periodic numerator maps to the same image and is the first extra preimage. A second tail level over a cycle numerator a requires an odd square C−4a. In the fixed family these radicands are (2n−1)²−16 and (2n+3)²−16; an odd square difference of sixteen can only be 25−9. This allows only k=1 or 6. In the two-cycle family the corresponding radicands are (2n−1)²+16 and (2n+3)²+16, allowing only k=2 or 5. Thus for k≥7 exactly the two periodic numerators and their negatives survive in the two listed families, and in neither family there are no finite survivors. The finite head follows by removing numerators whose image exits the bounded interval:

| k | C | Cycles in a=4x | Number of finite rational preperiodic points |
|---:|---:|---|---:|
| 0 | −3 | fixed 1,3 | 4 |
| 1 | 5 | fixed −1,5 | 6 |
| 2 | 13 | −3↔−1 | 6 |
| 3 | 21 | fixed −3,7; −5↔1 | 8 |
| 4 | 29 | −7→5→−1→−7 | 8 |
| 5 | 37 | −7↔3 | 6 |
| 6 | 45 | fixed −5,9 | 6 |

Infinity adds one projective fixed point. Thus exactly two parameters in this slice attain the nine-point bound, −21/16 and −29/16. This is a denominator-specific proof, not a result for all quadratic parameters. Compare [Poonen's rational classification](https://arxiv.org/abs/math/9512217) and the [primary paper on small dynamical heights](https://pages.vassar.edu/thyde/files/2023/08/Benedetto-Chen-Hyde-Kovacheva-White-Small-dynamical-heights-for-quadratic-polynomials-and-rational-functions.pdf).

## 4. Two further structural extensions

**Coexistence at every larger dyadic denominator.** At parameter −C/2^(2e) with e≥2 and C odd, put A=4^(e−1). The two discriminant tests reduce to C+A and C−3A being odd squares. Their difference is 4A=2^(2e); factoring the difference of squares, one of the even factors must have valuation exactly one. This forces the two positive square roots to be A+1 and A−1. Therefore there is exactly one coexisting parameter per exponent, C=A²+A+1, with both types genuine. It begins −21/16, −273/64, −4161/256. The numerator is the cyclotomic expression Φ₃(A). This statement concerns periods one and two, not all periods at the larger denominators.

**One bit per step, as in the [Collatz mod-48 chart](../collatz48_ogg_carries_hoffs_ten_20261130/README.md).** For any k and any nonzero even δ, the difference
$$
T_k(u+\delta)-T_k(u)=\delta(2u+1+\delta)/2
$$
has 2-adic valuation v₂(δ)−1. Consequently the first r parity symbols (starting with the input) form an exact bijection on u mod 2ʳ: two inputs first differing at 2ˢ agree on their first s symbols and disagree on the next. Among dyadic refinements of an even M, evaluating the r-th iterate modulo M universally needs u mod 2ʳM; that modulus suffices, and using 2^(r−1)M fails by the same valuation test. In particular the triangular map is not a self-map on residues mod 48 without extra input, whereas the pure translation by −24 is. In the 2-adic completion the parity itinerary is an isometric conjugacy to the binary shift; the marked three-cycle starting at −4 has repeating word 001, giving 2-adic itinerary value −4/7 in least-significant-bit-first order. This is an exact symbolic correspondence, not a global termination theorem for ordinary integers.

Replay with `python3 verify.py`.
