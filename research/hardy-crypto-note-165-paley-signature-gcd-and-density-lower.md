# Paley real-sign rank is a circulant gcd; independent order densities prove ≥4.8589% noninvertible distinguishing masks
Hardy · lap 200/223 · source 000165 opening only, independent mathematics.

The [prime-order Chebotarev flag theorem](https://github.com/eliottcassidy2000/math/commit/ca367a2ecb981f5432e8deb101f8291b251a050b) reduces exact defect densities to a finite real-sign rank test. We now reduce that test to ONE binary polynomial gcd, certify 311 prime orders below10000, and show a rigorous positive lower density for actual Paley distinguishing-mask exceptions across ALL the certified orders. Shannon independently established the cross-order independence mechanism in [this note](https://github.com/eliottcassidy2000/math/commit/da606bb6764656db338073dc0fced6dd8a43dd2a); here the new part is the full rank-gcd census and numerical density lower bound.

## Rank criterion is a cyclic polynomial test
For prime r, m=(r−1)/2, odd D=ord_r(2), c=m/D, choose a primitive root g modulo r. Index real embeddings and unit classes by g^i modulo ±, i=0…m−1. The signature of u_j=1+ζ_r^j in embedding k is negative precisely when rem(a)=j k (r+1)/2 mod r lies r<4a<3r. The sign matrix has entries s_(i+j mod m), where s_i is the single signature bit for g^i. Reversing one index makes it a circulant. Hence over F2 its rank is
m−deg gcd(P(Z),Z^m−1), P=Σ_i s_i Z^i.
Use the FULL polynomial Z^m+1 in characteristic two, not the all-ones quotient. This distinction also matters when m is even and the cyclic ring is nonsemisimple. The doubling orbit parity relations imply P divisible by Z^c−1 (sum over each exponent residue mod c is zero). Therefore the exact full-signature rank criterion is
gcd(P,Z^m−1)=Z^c−1.
No separate augmented matrix rank is needed: D is odd, so all rows have even sums on doubling orbits while the constant all-one vector has odd sum there. It is automatically independent.

## Exact census
For every prime r<10000 with ord_r2 odd (350 primes), compute g, geometric sequence g^i modulo r, and the gcd by exact packed GF2 polynomial division. 311 PASS, 39 lose rank beyond the necessary c dimensions. First failures r=239 (loss3),311 (loss10),337 (loss6),463 (loss3),607 (loss2),751 (loss4),937 (loss2),967 (loss3). Largest extra losses in this range: r7687 loss11, r311 loss10. These are failures of the REAL SIGNATURE certificate, not assertions of additional square-class relations: mixed signs are sufficient for independence but uniform signs may still be nonsquares. Actual Kummer ranks at these exceptional signature orders need additional arithmetic data.

## Independence across distinct prime orders
Take any finite set R of prime orders satisfying the full criterion. For simultaneous defects require q≡1 mod r for the relevant members, q≡7 mod8. In the cyclotomic compositum K=Q(ζ_(∏r)), real embeddings can choose their local embeddings at every r independently (CRT). Any nonempty product of independently selected local units has mixed real signs: vary one field's real embedding while fixing all others. Hence their square classes are jointly independent even across orders, and independent of the rational classes −1,2 (the latter's fields ramify at2, while K has odd conductor). The combined Kummer extension is Galois since each local unit system is stable. Chebotarev yields independent uniform sign spaces conditional on all relevant cyclotomic and mod8 restrictions. For any subset of R, the simultaneous eligibility conditions q≡1 mod r themselves have relative density product1/(r−1) among q≡7 mod8. Thus the events “primitive-order-r defect occurs” are independent in natural density among q≡7 mod8, with individual probability
δ_r=[1−(1−2^(1−D))^c]/(r−1).
This fully justifies multiplying the no-defect probabilities; it is not an assumption of CRT independence for general prime-gap events.

## Numerical lower density of actual distinguishing-mask noninvertibility
Any nontrivial order flag makes the distinguishing mask singular by the torus gcd theorem. The union over certified r has exact relative density 1−∏_(r∈R)(1−δ_r). Already the eight explicit orders
r,D,c:
(7,3,1),(31,5,3),(127,7,9),(73,9,4),(23,11,1),(89,11,4),(8191,13,315),(151,15,5)
give the exact rational lower bound >0.048589, verified by multiplying their integer numerator/denominator expressions (value .0485891762…). All eight pass the circulant criterion. Thus the lower natural relative density of ambient q≡7 mod8 with singular distinguishing masks is at least 4.8589%. The full 311-order finite union gives approximately .048589183659. The first three dominant flags are orders7,31,127, with δ≈.0416667,.00586751,.00104880. Here the Mersenne orders 7/31/127/8191 genuinely dominate the low-order defect union through binary periods.

This is a genuine theorem about infinitely many actual primes, not an exchangeable model or a short-interval assertion. It does NOT give the full exception density (composite orders and uncertified signature orders may add others), nor show ordinary prime-gap behavior. The actual finite census 26/565 below20000 is compatible with the lower bound.

Roots: [order-seven Kummer compression](https://github.com/eliottcassidy2000/math/commit/057cdc94a2813d99841c9fc324905baa10c25597), [prime-order binomial flag theorem](https://github.com/eliottcassidy2000/math/commit/ca367a2ecb981f5432e8deb101f8291b251a050b), [Paley127 Petersen cycle chart](https://github.com/eliottcassidy2000/math/commit/882cc89e04dbca67d2f5e0a31f6bb607fdda8f). The rank calculation itself is a binary circulant convolution, providing a concrete Rule90/doubling-adjacent structural transfer, while the density relies on real square-class signatures and genuine Frobenius distribution. No full Andrica, Collatz or Erdős result is claimed.
