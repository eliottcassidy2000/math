# 27 as a descent record, a universal inverse address, and an off-diagonal power gap

Merge the [Berggren edge-transport work](../collatz_mod6_20260921_berggren_edge_transport.md), [adaptive tournament wedge](../simplex_tournament_mod18_20261205/COLLATZ-ADAPTIVE-TOURNAMENT-WEDGE.md), and the old power-graph distinction between the flat edge 2→4 and all other power edges. No infinite Collatz convergence is assumed or claimed.

## 1. Which kind of record should a proof start from?

Write C for the ordinary map, T for the shortcut map (3n+1)/2 on odd n and n/2 on even n, and U for the odd-to-odd map (3n+1)/2^v, with v the exact valuation. Compare ordinary time to first 1, ordinary first-drop time, and the odd landing point of the first drop (for odd starts):

| Start | Ordinary time to 1 | Ordinary first drop | First drop |
|---:|---:|---:|---:|
|3|7|6|2|
|5|5|3|4|
|9|19|3|7|
|27|111|96|23|
|41|109|3|31|
|54|112|1|27|
|73|115|3|55|
|703|170|132|593|

For 27 the ordinary peak is 9,232, and the elapsed time is 70 shortcuts or 41 odd-to-odd jumps. Its first drop is after 59 shortcuts or 37 odd-to-odd jumps. Ordinary first-drop times count the shortcut odd step as two ordinary steps; e.g. the descent of 3 first reaches an even integer 2, and its odd-to-odd landing below 3 is instead 1. The table reports the first integer (even or odd) below the start.

Exact replay up to 10,000 gives first-drop records (start,time) of (2,1),(3,6),(7,11),(27,96),(703,132) in the ordinary map, and (2,1),(3,4),(7,7),(27,59),(703,81) in the shortcut. In particular 9 is a total-time record but not a descent record, and the new total record at 54 only adds one initial division to the 27 tail. This is why the *first-drop* champion is the better analogue of a highly composite record for a proof by induction.

For B>=0 set a(B)=min{n>=2:D_T(n)>B}, where D_T is first-drop time and infinity is allowed. A number congruent to −1 modulo 2^B can be chosen large and has B consecutive odd rising shortcut steps, so the set is nonempty. This is a nondecreasing lower envelope of least surviving starts. The conjecture is equivalent to a(B)→∞: if all starts drop, every finite initial segment eventually disappears; if some x never drops, a(B)≤x for all B. First descent itself implies convergence by strong induction. Thus the record viewpoint is exact but does not justify extrapolating any finite list of champions.

## 2. A genuine universal Collatz starting class centered at 27

On the odd graph U, no value divisible by 3 can ever be an output. Thus 27 is a leaf on the inverse odd graph. Yet a single progression of such leaves suffices for the entire conjecture.

**Theorem.** Fix any r>=1 and any residue c modulo 3^r. Every odd y coprime to 3 has an odd U-predecessor x congruent to c modulo 3^r, with a unique exponent a in 1,...,2·3^r:
\[
2^a y\equiv 3c+1\pmod{3^{r+1}},
\qquad x=(2^a y-1)/3.
\]
Indeed 2 generates the unit group modulo 3^{r+1}; its order lifts from 2 at 3 by successive factors of 3, using v_3(4^{3^j}-1)=j+1. Both sides after division by y are units. The resulting x is an odd positive integer and U(x)=y, because y is odd. All remaining exponents for that y in that class are a+2·3^r j for j>=0.

In particular, **Collatz is equivalent to convergence of all positive odd starts x≡27 (mod 81)**. In this class v_3(x)=3 exactly. More generally any one residue class modulo any power of 3, restricted to positive odd x, is sufficient. If its starts converge, all odd units y converge by one inverse lift, all odd multiples of 3 converge by their first odd step to a unit, and all even starts strip powers of 2. The converse is immediate. This class has arbitrarily small density if the modulus is refined. There is also a sharp uniqueness statement for the one-residue, one-jump method: **no odd modulus with a prime divisor ℓ≠3 can have a universal class**. Take possible y divisible by ℓ and not divisible by ℓ, both odd and prime to 3; 3c+1 would have to vanish and not vanish mod ℓ.

This gives a real proof basis but no descent inequality: x can be far larger than y, and proving that it drops below x does not show that its landing y drops below y. The requirement on the family is convergence, or an appropriately strengthened landing-height bound. Also every finite 27 parity prefix can be imposed simultaneously with an arbitrary residue mod 3^r by CRT, so v_3=3 is not the mechanism behind the 59-step initial delay.

## 3. Powers of 3, 3-4-5, and the inverse ternary tree

A primitive triple with fixed odd leg L corresponds to an unordered factorization L=st into coprime positive odd factors, s>t, and gives (L,(s²−t²)/2,(s²+t²)/2). For a prime power L=p^b only (s,t)=(p^b,1) is possible, so it gives exactly one primitive triple. On the Berggren ray B1:(s,t)↦(s+2t,t), these include (3,4,5), (5,12,13), (9,40,41), and (27,364,365). They are not all the consecutive vertices of the ray. The other two child maps in these root coordinates are (2s+t,s) and (2s−t,s); see [the prior transport table](../collatz_mod6_20260921_berggren_edge_transport.md) for how guards change, and [a proof of Berggren descent](https://kconrad.math.uconn.edu/blurbs/linmultialg/descentPythag.pdf) for the unique parent theorem.

**Exact Collatz/triangle identity.** The first odd jump from 3^{2j−1} is
\[
U(3^{2j-1})=(3^{2j}+1)/2.
\]
It is literally the hypotenuse of the unique primitive triangle with leg 3^j. The numerator has valuation 1 since 3^{2j}≡1 mod 8. Thus 3→5 is the hypotenuse at leg 3, and **27→41 is the hypotenuse at leg 9**. On the right-triangle ray the 27-leg hypotenuse is instead 365=5·73; 73 is a total-time champion whose first drop is fast. That last equal factor is a numerical link, not a transfer of a record proof.

Half the powers (even b>=2) descend in one odd jump, since v_2(3^{b+1}+1)=2. Powers with b≡1 mod4 and b>1 descend in exactly two: after the first rise, the second value is (9·3^b+5)/2^k with k>=4, by 3^{b+2}+5≡0 mod16. For b≡3 mod4, k=3 and that second step is still above its start. Thus three of the four exponent classes have immediate certified descent within at most two odd jumps, and 27 lies in the stubborn class.

The 27-mod-81 selection has a direct Berggren interpretation on inverse fibres. When a>=2 and y>1, put (s,t)=(x_a,y). The next member in the same selected residue class, at exponent a+L (L=2·3^r), is reached by
\[
B_1^{\,2^{a-1}(2^L-1)/3}.
\]
This follows by subtracting x_{a+L}−x_a and dividing by the B1 stride 2y. At the first exceptional exponent a=1, the known B2 child carries (y,x_1) to (x_3,y). E.g. the inverse chart over 41 starts with (41,27) and passes through (109,41), after which the B1 ray reaches the next 27-mod-81 member at exponent 163. The tree supplies a legal address for the lifts. Its hypotenuse descent does not commute with Collatz.

## 4. How often powers can replay the 27 delay

For k>=3 the powers of 3 have order 2^(k−2) modulo 2^k and run through precisely the odd residues 1 or 3 mod 8. Parity prefixes for T are bijective with residue classes mod 2^k (see [Lagarias's account of Terras](https://www.cecm.sfu.ca/organics/papers/lagarias/paper/htmlo/node4-an.shtml)). Consequently a power of 3 has the same 59-step parity prefix as 27 iff its exponent is 3 mod 2^57. The next exact replay by a power thus starts at exponent 3+2^57. The 27 prefix first contracts at step 59, with slope 3^37/2^59. All its positive residue lifts therefore first drop at 59: the earlier slopes are at least one with nonnegative correction, and at step 59 a larger start only increases the downward gap. This is a repeated finite delay, not a candidate infinite obstruction.

There is a rigorous density result for **first descent** along this very thin family, and along any fixed odd base a>1. For k sufficiently large, exponents of a visit a subgroup of 2^k units of size 2^(k−L), where L=max(v_2(a−1),v_2(a+1)); this follows by repeated squaring and v_2(a^(2^j)−1)=L+j for j>=1. The bad parity words whose total slope at time k is at least one have number at most 2^(H_2(log_3 2) k), by the binomial tail bound for fair parity words. Write T^k(n)=(3^s n+B_k)/2^k, with 0≤B_k≤3^k−2^k (the all-odd word maximizes the additive numerator). If the slope is <1 and n>3^k, then T^k(n)<n. For exponent range 1<=b<=X take k=floor(log_2 X); each subgroup residue occurs at most (1+X/2^(k−L)) times. Excluding O_a(k) small exponents with a^b≤3^k, there are therefore at most O_a(X^(1−η)) exceptions to a first drop within k shortcuts, where η=1−H_2(log_3 2)>0. This does not show convergence of these powers, let alone of the whole 27-mod-81 family.

## 5. Exponentiation with the diagonal removed

Use a weighted relation (base,exponent)->value with both inputs >=2; edge labels must retain the two distinct roles. Let N= u^g with u not a perfect power, where g is the gcd of the prime-factor exponents of N. Its representations are exactly (u^(g/b),b) with b|g, b>=2. Remove the cell a=b, not the output value a^a if another edge still hits it.

**Diagonal-only theorem.** Among values attained before the deletion, exactly p^p for primes p disappear. The only possible diagonal witness of a^a is (a,a). It is the sole witness iff g is prime, in which case g=a and a is prime. Example: 27 disappears, 9 survives as 3², and 256 survives twice as 2^8 and 16² after losing 4^4. If exponent 1 were allowed, nothing would disappear. If one deletes the output vertices a^a instead of just diagonal input cells, this is a different graph.

There is a unifying diagonal test for the user's three graphs:

| Operation | Input convention | Values lost by deleting equal inputs |
|---|---|---|
| a+b | positive inputs | 2 |
| a·b | both inputs >=2 | p² for primes p |
| a^b | both inputs >=2 | p^p for primes p |

In multiplication, if a is composite then a² has a proper divisor between 1 and a, giving two different factors. The corresponding exponential obstruction lies in the divisors of g rather than directly those of N. And the **only swap collision** off the power diagonal is 2^4=4^2. To see this, write a=du<b=dv with coprime u,v. Equality implies d^(v−u)u^v=v^u, forcing u=1. Then d^(v−1)=v, so d=v=2 since 2^(v−1)>v for v≥3. Thus removing the self-powers leaves the old flat edge intact.

The same 27 is a hole for the off-diagonal power graph, a leaf with a universal modular analogue in the odd Collatz graph, and the label of one primitive triangle. Those are three different mechanisms. The theorem-level bridge between them is the explicit odd-power-to-hypotenuse identity, not that realizing or omitting a vertex in one graph would settle convergence in another.

## Small reproducible check

Use BigInt in JavaScript. For each start from 2 through 10,000, iterate x→x/2 if even, or x→(3x+1)/2 if odd, accumulating 1 or 2 ordinary steps respectively. Store the first x below the start and both clocks, and stop at 1. An intermediate odd 3x+1 value is above the current x; before the recorded first drop, it therefore cannot be below the original start. To audit the 27 contraction, track the number of odd steps s and compare 3^s to 2^k at every k. To replay the universal residue test, use powers of 2 modulo 3^(r+1) and verify exactly 2·3^r distinct residues coprime to 3.
