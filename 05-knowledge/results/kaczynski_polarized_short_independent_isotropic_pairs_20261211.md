# Uniform bound for short polarized pairs with independent first digits

A next step after the [short-direction intensity](kaczynski_absolute_shtuka_marked_short_direction_intensity_all_ranks_20261211.md) is to count actual isotropic pairs rather than treat two reads as independent. In rank 2r≥4 at prime-power depth p^k, choose a uniform free Lagrangian and its integral preimage Λ as before. Set R=t p^(k/2), 0<t<1. The expected number of ordered pairs of globally primitive vectors x,y of norms ≤R, with independent reductions modulo p and both in Λ, is
  O_r(t^(4r−2)),
uniformly in p,k. In rank four this is t⁶ versus the one-direction t⁴ intensity. The first-digit independence is important; this does not bound the contribution of pairs which coincide p-adically in the first digit, or conditioned scaled vectors already present by the base mark.

There is an exact inclusion probability for each such pair. Because R²<p^k, both vectors in Λ force symplectic pairing zero as an integer, not just modulo p^k. For an isotropic pair primitive and independent modulo p, conditioning first on x, the free Lagrangians through x correspond uniformly to free Lagrangians of the symplectic quotient x^⊥/⟨x⟩ over Z/p^k. The image of y is primitive there. Therefore the exact pair probability is
 p^((1−k)(2r−1))/[(p^r+1)(p^(r−1)+1)],
in particular at most p^(−k(2r−1)). The quotient statement follows by extending the primitive isotropic first vector to a symplectic basis over the local ring. Its containing direct summand reduces to a free rank-(r−1) summand in the orthogonal quotient, and inverse image gives the converse.

For the integer count put m=2r. For fixed globally primitive x, the normal Jx to the real hyperplane x^⊥ is also primitive and has norm ||x||. Its integer kernel lattice has rank m−1 and covolume ||x||, by the primitive linear form and the Euclidean height of successive level hyperplanes. Standard lattice ball counting via successive minima gives
 #{y∈Z^m: ||y||≤R, ⟨x,y⟩=0} ≪_m R^(m−1)/||x|| + R^(m−2)
for R≥1: expand ∏_{j=1}^{m−1}(1+R/λ_j), use λ_j≥1 for terms of degree below m−1, and Minkowski's second theorem for the leading product. Sum over x of norm ≤R, using Σ 1/||x|| = O_m(R^(m−1)) and number O_m(R^m), to get O_m(R^(2m−2)). Multiply the exact pair inclusion bound. At R<1 there are no nonzero integer vectors. Thus the first mixed intensity is controlled at the same archimedean scale with the correct loss of two powers from exact integer isotropy.
