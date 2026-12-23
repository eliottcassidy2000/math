# The Pollock cover uses fixed quadratic twists; its constant factor is Fermat's cubic

Standalone pure mathematics pass 000065 (manifest planted-XOR PKE, source methods excluded). Continuation of the explicit six-curve trace bank. No security application.

## Uniform twist law
At every finite field k of size q and characteristic ≥5, vary a∈k*. Let χ(a) be its quadratic sign and let e_i(a) be the six elliptic traces from the preceding proof. Then
 e_1(a)=χ(a)e_1(1), e_2(a)=χ(a)e_2(1),
 e_4(a)=χ(a)e_4(1), e_5(a)=χ(a)e_5(1);
 e_3(a)=e_3(1), e_+(a)=e_+(1).
Thus all a-dependence is in one shared quadratic bit, not six independent twist choices. Over the extension adjoining √a, the original ternary cubic family itself becomes a=1 by coordinate scaling and a target rescaling t→t/a^(3/2).

Proof on the actual six curves: Q2 and Q4 have respective factors a³ and a, hence quadratic twists. Q3 is already constant. In Q+ rescale Z=az and remove the overall square a⁴; in Q− the overall factor is a⁵, hence a twist. For Q1 use t=a√a·s, remove overall a⁶; the descent cocycle of changing the sign of √a acts as s→−s, y fixed. On the genus-one H¹ it acts by minus one (the differential ds/y changes sign). Therefore Q1's trace multiplies by χ(a). Subtract Q2 from Q4 and Q1 from Q− to get the remaining elliptic complement traces. These arguments apply over arbitrary finite extension fields, with their own quadratic character.

## Fermat cubic is the constant E3
E3's equation y²=−(4z³+36z²−12z+1)/27, after X=−z−3 and scaling y, is the quadratic twist by 3 of
 E': y²=X³−30X−253/4.
The untwisted curve E' is 3-isogenous over Q to E0:y²=x³−1/4. Indeed E0 has a Galois-stable order-three subgroup with the two nonidentity x-coordinates equal to 1 (y=±√3/2). The order-three assertion follows from ψ3(x)=3x(x³−1). Vélu's quotient formula gives a'=−5·2·3=−30 and b'=−1/4−7·2·(5−1/2)=−253/4. Twisting the isogeny by 3 produces an isogeny to y²=x³−27/4, which under x' =4x, y'=8y becomes y'²=x'³−432. This is the Fermat cubic u³+v³=1: x'=12/(u+v), y'=36(u−v)/(u+v) is its standard birational map (the identity follows by cubing u+v). Consequently at every good prime and extension
  e_3 = T_q
exactly, where T_q is the very same plane cubic infinity trace in the ternary Pollock count. No CM conjecture needed. Direct substitution in the j-formula gives j(E')=−12288000 (the conductor-3 order CM value), whereas E0 has j=0. The isogeny identifies their point-count Frobenius traces despite unequal j.

Thus the six-curve arithmetic bank needs only five new traces once the infinity trace has already been computed. The entire genus-13 trace separates into
 χ(a)[e_1(1)+2e_2(1)+4e_4(1)+2e_5(1)] +2T_q+2e_+(1).
This is an explicit two-branch twist law across good primes and all extension fields.

## Verification and a remaining target
The Fermat/E3 trace identity matched all 44 primes 5≤p≤199 by separate quadratic-character sums. There is a further *experimental* equality e_4(1)=e_1(1) at all the same 44 primes, hence also in both tested a squareclasses by the proven twist law. No isogeny or general proof for this equality is claimed here; it is a concrete next target that would reduce the bank further. The five-new-trace reduction above does not depend on it.

Three archive roots: the level-11 newform Frobenius marked trace (a literal elliptic isogeny rather than a numerical echo), Fermat-prime odd-cycle squareclass filter (one twist shared among four factors), and the j=1728/163 Ramanujan approximation thread (here a different concrete CM invariant −12288000). The constant factor and its two-isomorphism-class descent are a verified cross-place algebraic chart, not yet the absolute shtuka.

Preceding curve bank https://github.com/eliottcassidy2000/math/commit/abd41fa5a6acb19a45b6314f38e76781f27691af .
