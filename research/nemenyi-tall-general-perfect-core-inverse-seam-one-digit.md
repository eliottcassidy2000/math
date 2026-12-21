# One more sixth-center digit for every tall defect

Take the minimal-field rotating perfect-core family at p≥5. Set s=e−1≥2. For **T≥3s**, the sixth ordinary Aut group has a central element of exact order p^(T−3s+1). This improves the [unrestricted center-diagram bound](https://github.com/eliottcassidy2000/math/blob/082086b8b919e3ccaa34b4f5a845b3900ed19b82/research/euler-tall-general-sixth-center-inverse-seam.md) by one digit, including a nontrivial central element at T=3s where that construction gives zero. It extends the [perfect-core improvement when s=2](https://github.com/eliottcassidy2000/math/blob/744cb819f1a970235bdf8b3e416e1ffedd5fdbb5/research/riemann-tall-e3-remove-a-digit-from-inverse-seam-cutoff.md). For s=2, stronger bounds using the p-core power tensor are known below this range.

## Remove the two length-s source inputs intrinsically

Write the fifth group as G₅=J×W with W=AGL₂(Z/p^s)×(M⋊Aut K) in the [full fifth seam](https://github.com/eliottcassidy2000/math/blob/0a862340ef8f30046ef53ab257c67ca806353a85/research/automorphism-tower-perfect-rotation-fifth-full-seam.md). Let I be the perfect residual of J. Its nonabelian simple factors are the large seed-simple type, absent from W, whose nonabelian simple factors are PSL₂(F_p). Thus I is characteristic in G₅: its image under an automorphism projects trivially into W (a nontrivial projection would have a seed-simple composition factor), and projects into I in J by perfection. Its centralizer in J is trivial. Therefore W=C_(G₅)(I) is characteristic. The projection onto W is not assumed characteristic.

Put A=(W_ab)_p, Z=Z(W)_p, and i:Z→A for the natural map. Let l=T−2s≥s. The fifth-seam calculation after removing J says precisely:
* A has a long cyclic part of length l and all other primary input lengths are at most s−1: two length-(s−1) determinants and three order-p coinvariant slots.
* Z has a long part of length l and three short order-p slots. On the long part i is multiplication by p^(s−1); the only possible extra center image is a short determinant-source bit when s=2.
* Consequently p^(s−1) A⊂i(Z), and p^(s−1) kills ker i.

These facts use the carry and its actual field and affine companions. In the full group the two discarded source rails are length s, so the first containment fails there.

## Lift the shorter input but still kill the outside cross maps

For x∈A, lift p^(s−1)x to z∈Z and define h_W(x)=p^(s−1)z. The kernel bound makes this choice-independent, additive, and equivariant under every automorphism of W. It satisfies h_W i=p^(2s−2), and its image has exponent exactly p^(l−s+1) because the only nonzero output is multiplication by p^(s−1) on the long rail.

Extend to h:G₅→Z by killing J and factoring through the primary abelianization of W. For any automorphism of G₅, the image of J centralizes W, hence lies in J×Z(W). Its cross-coordinate is a homomorphism J_ab→Z(W), and its p-image is killed by p^s because the two J primary rails have length s. Since 2s−2≥s, h_W i kills these cross values. Hence h is equivariant under the whole ordinary Aut(G₅), not only automorphisms preserving the named split projection.

Now g↦g h(g) (write the central correction multiplicatively here) is a central element in Aut(G₅). It is an automorphism because it is the identity modulo Z and acts on Z by a principal unit 1+p^(2s−2). Its n-th power uses the geometric sum ((1+p^(2s−2))^n−1)/p^(2s−2), of valuation v_p(n) for odd p. Thus its exact order is p^(l−s+1)=p^(T−3s+1).

## Why the improved level is sharp for this reduced diagram

Even after removing J, one of the length-(s−1) inputs, the determinant of the affine companion, has zero center-image projection. A formal shear of that input into any p^(s−1)-torsion point of the long input, fixing Z and all other inputs, preserves i. Therefore an equivariant reverse read for *all* automorphisms of this reduced diagram must kill that top input torsion. Its long-to-long component is divisible by p^(s−1), exactly the depth of h_W. Improving the actual group lower bound again would require more structure (for example the power tensor) than the reduced diagram. No assertion about the entire sixth center or first complete rung follows here.
