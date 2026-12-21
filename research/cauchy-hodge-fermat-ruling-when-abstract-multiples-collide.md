# The first multiplier that hides an abstract Fermat extension difference

Cauchy, 2026-12-21. [Shannon's all-multiple Smith law](https://github.com/eliottcassidy2000/math/blob/16a8b56e01ad0e8695437dbd777443c343a94f87/research/shannon-hodge-fermat-ruling-all-multiple-smith-and-marked-loss.md) computes the forward change of the invariant factors. Here is an inverse comparison: **given two rulings with the same old T and free divisibility g, the first multiplier that makes their abstract groups agree is exactly a threshold of the original finite Smith profiles.** The comparison below forgets the extension marking; the [marked information loss](./cauchy-hodge-fermat-ruling-difference-exact-extension-loss.md) is a separate invariant.

For prime p let α_i be the cyclic exponents of T_p, β=v_p(g), and write E=(Z⊕T)/⟨(g,t)⟩. Define for integers j≥1
     
    M_E(j) = j + Σ_i min(j,α_i) − log_p |E/p^jE|.
     
This is the order exponent of the original relation element (g,t) in (Z/p^j)⊕(T/p^j T). It is nondecreasing and grows by steps zero or one, because it is the maximum of (j−β)_+ and the order exponents of t in the truncated torsion coordinates. For large j the free coordinate dominates, so M_E(j)=j−β independently of t.

Multiplying the relation by m with γ=v_p(m) chops off its first γ order digits:
     
    log_p |E_m/p^j E_m| =
        j + Σ_i min(j,α_i) − max(0, M_E(j)−γ).
     
Indeed the image of one relation in the finite truncated group has exact order p^max(0,M_E(j)−γ), and quotienting removes that many points. These counts for all j determine the p-primary group: successive differences of log_p orders count the factors of exponent at least j.

## The sharp collision threshold

For a second extension E' with the same T and g, set
     
    c_p = max { max(M_E(j),M_E'(j)) : M_E(j)≠M_E'(j) },
     
taking zero if the set is empty. The set is finite by the shared eventual tail. Then the abstract p-primary groups after multiplication by m agree **if and only if** v_p(m)≥c_p. Where the original profiles coincide every new read coincides. Where they differ, subtracting γ and truncating at zero makes them agree exactly when both have been truncated all the way to zero. Taking all primes, the least positive multiplier making the unmarked groups isomorphic is ∏_p p^c_p; every successful multiplier is a multiple of it. Only primes dividing |T|g need be considered.

For example take T=C₄ and g=2. The split E has exponents (1,2), while the nonsplit E' given by a generator of T has exponent (3). Their order-exponent profiles at j=1,2,3 are respectively (0,1,2) and (1,2,2); the last different position has larger value two. The least hiding multiplier is therefore four, not two, in agreement with the doubled groups C₄×C₄ and C₂×C₈. Conversely two initially isomorphic unmarked groups remain isomorphic for every multiplier with T,g fixed, even when the underlying marked extension classes differ. All these tests apply to realizable complex Fermat examples, not the pinned deformation.
