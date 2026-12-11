# One cubic governs both Bose and Singer charts for the seed {0,1,3,8}

December 11, 2026. For the ordinary undilated four-mark seed, the quadratic Bose and cubic Singer chart tests are **different Frobenius types of the same cubic**. They cannot both work over the same field. This does not settle which chart, if either, works for infinitely many primes, or general Erdős #44.

Let H(v)=v³+v−1 and write its roots v₁,v₂,v₃. They sum to zero and multiply to one. Exclude characteristic 31 first, so the roots are distinct.

## Bose reads the ratios to the fixed root

If the effective Bose generator u is outside F_q, set u'=u^q. The 3-mark implies u+u'=−1. With N=uu', the 8-mark implies
    G(N)=N³−4N²+3N−1=0:
indeed (P₈(u)−P₈(u'))/(u−u')=−G(N), by the recurrence s_(k+2)=−s_(k+1)−Ns_k for the divided power differences.

The change N=(1−v)^(−1)=v^(−3) identifies the roots of G and H: expanding H(1−1/N) gives G(N)/N³. Moreover the two roots of X²+X+N for N=v_i^(−3) are exactly
    v_j/v_i and v_k/v_i    (i,j,k distinct).
Their sum is −1 and their product is 1/v_i³. Thus a Bose candidate needs a fixed root v_i whose *two other roots are exchanged*; its candidate generator is the actual root ratio. This is the transposition type of Frobenius, not just a matching discriminant. The split type gives only ratios in the base field, and the 3-cycle type gives no fixed norm.

In a transposition case the norm of the candidate is a cube in the base field: N=v_i^(−3). Therefore if q≡1 mod 3 it cannot be primitive. Over a prime field with p≠1 mod 3, v_j^(p+1)=1/v_i gives
    u=v_j^(p+2).
As gcd(p+2,p²−1)=gcd(p+2,3)=1, the order test is exactly whether the nonrational cubic root v_j is primitive in F_(p²)*. A power of p-Frobenius can be a transposition only when p-Frobenius itself is a transposition and the power is odd. Thus these ratios already lie in F_(p²), and an undilated primitive candidate forces q=p.

## Singer reads the three-cycle and the norm-one order

A Singer line containing 1,u,u³ gives u³=A u+B with B≠0. The u² coefficient in u⁸ is A³+B², so the 8-mark requires A³+B²=0. Then A≠0 and s=−B/A satisfies s²=−A and s³=B. Thus v=u/s obeys H(v)=0. Conversely any degree-three root v of H gives the required four marks on span(1,v).

It follows that this chart needs the **3-cycle** Frobenius type. Also every such v has norm one. The image of the norm-one subgroup in F_(q³)*/F_q* has index gcd(3,q−1), so an undilated Singer generator again requires q≠1 mod 3. In that case the projective generator test is exactly full order q²+q+1 of v inside the norm-one group.

If H is irreducible over F_q it was already irreducible over the prime field, with extension degree coprime to 3. In particular v lies in F_(p³) and has order dividing p²+p+1; a primitive projective class again forces q=p. For a fixed dilation, replace the required projective order by its cyclic d-th-power order, and this bounds the possible degree of q over p. Characteristic 31 has repeated rational roots and neither Frobenius type. Characteristic two has the irreducible H over F₂, but the only possible undilated Singer base q=2 has modulus seven, on which the four specified marks are not distinct. No characteristic-two Bose transposition is possible.

## A single algebraic unit, two different prime tests

For primes p>3, p≠31, the necessary type and congruence filters are:
* Bose: transposition and p≡2 mod 3; then test a nonrational cubic root for full order p²−1.
* Singer: 3-cycle and p≡2 mod 3; then test a cubic root for full order p²+p+1.

H is irreducible over Q and has discriminant −31, so its Galois group is S₃. Its unique quadratic subfield is not Q(√−3). Chebotarev therefore gives densities 1/4 and 1/6 for the two **prefilters**, respectively; it says nothing here about the subsequent primitive orders. The replay finds Singer primes 5,41,59,71,101,107,… and Bose primes 3,17,23,29,89,… . The two prime lists cannot overlap. For the prime Ruzsa chart the 3-mark similarly forces effective generator −2, but P₈(−2)=−85 differs from 8 by −93: only characteristics 3 and 31 can occur, and neither yields an undilated chart (−2 has order ten at 31).

This recovers the shared discriminant geometrically: the Bose chart reads ratios of two roots over a fixed root, whereas Singer reads the original roots individually.
