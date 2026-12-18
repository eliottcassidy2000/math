# One dyadic address controls both adjacent Pell-rung continuations

The [post-spill law](./pell-collatz-post-spill-exact-dyadic-continuation.md) gives the individual word densities. Comparing two neighboring rungs on the **same** odd index j requires one joint test, not a product of those densities.

Write n=2^(t−1)j, let m_t=S_n/2^t, and put U_t=m_t². At the next rung use 2n with the same j. Pell doubling gives S_(2n)=2R_n S_n and R_n²=1+2S_n². Consequently

    U_(t+1) = F_t(U_t),   F_t(u)=u+2^(2t+1)u².

This is a bijective isometry of the dyadic class 1 mod 8: the difference F_t(u)−F_t(v) is (u−v)(1+2^(2t+1)(u+v)), whose second factor is odd. At every finite precision this is injective on the class and hence bijective; compatible inverses give the 2-adic inverse. Also v₂(F_t(u)−u)=2t+1 exactly. In the normalized Pell leg, not the unnormalized Collatz landing, the adjacent rungs therefore agree through 2t+1 low bits and first differ at bit 2t+1 (zero-based).

## Exact joint address criterion

A finite word at rung t of total halving count E specifies one odd landing Y mod 2^(E+1). Let b_t=1 for odd t and 2 for even t. Compute

    u = (2^b_t Y−1)/3^(t+1) mod 2^P,  P=E+1+b_t.

Reject if its reduction mod 8 is not 1; otherwise the word specifies U_t≡u mod 2^P. Perform the same conversion for the word at rung t+1, getting v mod 2^Q. The two words occur at one common odd j if and only if their individual tests pass and

    F_t(u) ≡ v mod 2^min(P,Q).

Necessity is doubling. For sufficiency, use the inverse permutation of F_t at precision Q; it gives exactly one class of U_t modulo 2^Q. The two dyadic classes are nested when compatible and reduce to one class at precision max(P,Q). The Pell-index isometry and four-to-one square map from the earlier proof give exactly four odd j residues modulo 2^max(P,Q). Thus the joint density is zero or 2^(3−max(P,Q)) among odd j. This is the larger precision, not the sum of the two precisions. The same argument composes any fixed finite ladder of neighboring rungs by transporting each desired class back to the first one.

This is a shared-address compatibility rule for finite post-spill certificates. It does not ensure an infinite survivor corresponds to a positive ordinary integer index, and it is not a general Collatz descent estimate.
