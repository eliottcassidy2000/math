# Complete rectangular four-mark square classification

Combines [Kaczynski's arbitrary rectangular carry freeze](https://github.com/eliottcassidy2000/math/commit/b5f80d3e7bef259ce0876272adcace4da911f2b3) with our [non-extreme invariant-center energy](https://github.com/eliottcassidy2000/math/commit/dd35d597acf56dfd16656a132c5df02e3d0d05b4). No de Bruijn extrapolation. Let a,b be distinct positive coprime integers and g>=1, M=(1+10^(ga))(1+10^(gb)). If x and M²x have eventually only 6/7 digits then x is rational. In fact there is an exact two-state carry trace for all a,b,g.

By the rectangular carry freeze, the genuine binary carry c is constant on each g-lane. The local equation with adjacent carry phase d is T²u=10c−d+v, T=(1+S^a)(1+S^b). Low carry lanes are identically zero (K=0 or -1). High→high K=9 and high→low K=10 both meet the invariant-center condition, forcing eventual (T*T)u=K+u and periodicity, with mean respectively 3/5 and 2/3. Thus the earlier unresolved constant-high residual language is closed.

## The unit spectral family of the primitive rectangle
A nonconstant frequency ζ satisfies P(ζ^-1)P(ζ)=1, P=(1+X^a)(1+X^b). The four roots plus -P(ζ) form a five-root vanishing sum: P(ζ) is a root of unity by Kronecker (all conjugates have unit modulus). Use the weight-five pentagon or opposite-pair-plus-triple classification.

Pentagon: because gcd(a,b)=1, only primitive fifth roots, present iff {0,a,b,a+b} distinct mod5. Let e5 be its indicator.
Pair includes -P(ζ): the remaining three input roots form an equilateral triple. The gcd of exponent differences of ANY input triple is gcd(a,b)=1; hence primitive third roots only. These are present iff both a,b nonzero mod3. Let e3 be its indicator.
Pair of input roots cancels: the two remaining input roots sum to unit length and have ratio of order3. The two possible parallel-pair partitions have both differences a or both b, impossible to have order2 and3 simultaneously. The diagonal pair partition has differences a+b and |a−b|, whose gcd is either1 or2. If opposite parity, both differences odd and no mixed pair since both have v2=0. If both odd, the two differences are even and their gcd2, so any compatible order is exactly12. Directly at primitive ζ12, |1+ζ^k| has values 2,sqrt(2+sqrt3),sqrt3,sqrt2,1,sqrt(2−sqrt3),0 and their reflection as k runs 0..11. Two factors can multiply to1 only if both exponents are multiples of4 (excluded by gcd1) or one in {1,11}, the other in {5,7} modulo12. Let e12 be this latter indicator. In particular e12 implies e3.

Thus the complete nonconstant unit spectrum is among Φ3, Φ5 and Φ12 with the explicit indicators above.

## Exact lane multiplicities
High→high: mean 3/5 forces a pure 5-primary mode (average over prime-to-5 part of the period; absence of pure five frequencies would require that average on every 5-lane to have denominator5 despite its prime-to-five orbit length). The primitive period5 family is independent of the 3/12 family by CRT. Binary additive functions cannot vary independently on both, so only period5 of weight3 survives. There are exactly 10e5 marked words. Conversely their spectral support implies T²u−9 binary: the normal unit modes preserve centered squared norm and the mean; for an integer tape these two quantities force every entry binary. Or compute directly by the four-residue period5 rule.

High→low: mean2/3 forces e3 and forbids independent 5-period variation. If e12=0 there are exactly three period-three words of weight2. If e12=1 write period12 as Z/3 × Z/4. The spectrum consists of the constant, pure mod3, and products of nontrivial mod3 characters with primitive mod4 characters. Thus u(s,t)=2/3+f(s)+z(s,t), where z(s,t+2)=-z(s,t) and sum_s z(s,t)=0. Binary means on each mod3 shore lie in {0,1/2,1} and sum to2. Either they are (0,1,1) in some order (three period-three tapes), or (1,1/2,1/2). In the latter, the two variable shores are complementary with opposite second half; choose two independent bits in one shore (four choices), and the constant-one shore (three choices). This gives exactly twelve additional primitive-period12 words, total15. All satisfy (T*T)u=10+u, hence T²u−10 is binary by preserved centered norm and mean as above. Therefore the high→low multiplicity is exactly 3e3+12e12.

Low lanes (0→0 and 0→1) are identically zero, unique in each case. Actual carries telescope to the true decimal relation, so arbitrary lane choices consistent with a cyclic carry word realize actual tapes; there is no hidden joint condition.

## Result: exact marked transfer
    A(a,b)=[[1,1],[3e3+12e12,10e5]].
Number of purely periodic admissible 6/7 tapes with named starting phase is tr(A(a,b)^g). Every eventual tail has period dividing 60g; only some of those factors are needed for a given indicator pattern. In the familiar a=1,b=2 case, e3=e5=1,e12=0 gives [[1,1],[3,10]]. A new irregular example a=1,b=5 gives [[1,1],[15,0]]: fifteen-colored independent sets on the carry cycle instead of the three-colored clock. Thus counts at g=1,2,3 are 1,31,46. At a=1,b=7 all indicators equal1 and transfer [[1,1],[15,10]] gives counts 11,131,1496 at g=1,2,3. These are genuinely different rectangular carry closures, not numerical analogies.

Independent exact cyclic audit: checked all 4096 twelve-bit words for each of (a,b)=(1,2),(1,3),(1,5),(1,7),(3,5),(2,3),(3,4),(2,5),(3,7),(5,7). Counts in band10/11 respectively 3,0,15,15,0,0,0,3,0,3, agreeing with the formula. The period5 criterion was independently checked by the previous primitive-four-tap scan. 

## Historical splices
- [Rectangular binary seam Smith shortcut](https://github.com/eliottcassidy2000/math/commit/4639e28c9f75e2d916b0e4db3ffbf2319cf4c3cd): the rectangular energy and carry transfer are now two named compatible stages.
- [2×3×7 CRT cuboid](https://github.com/eliottcassidy2000/math/commit/a757bfbbfd7762b3a52615bde414203d767aeb23): the genuine mixed 3×4 carrier is the extra twelve-period lane family, absent in the three-only AP model.
- [Pentagon graph vs hexagon identities](https://github.com/eliottcassidy2000/math/commit/f17bc9393834e36f1aeca69f75759e4981bdcd57): constant high vs moving high carry are literally five vs three/twelve frequency channels; CRT enforces independent closure. 
This solves arbitrary rectangular four-mark squared-multiplier rigidity and the exact marked count, not all nonrectangular four-mark carry freezing, and still does not single out pi rather than a scaled partner.
