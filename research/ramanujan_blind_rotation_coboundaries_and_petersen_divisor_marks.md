# A zero-total mask can hide an irrational rotation, but not the Petersen seam

## 1. Returning to the Berggren small denominators

The [visible-convergent criterion](https://github.com/eliottcassidy2000/math/blob/76f6ecf4acc3abb787541ac580d009c2d51d8a3b/research/ramanujan_berggren_mask_visible_convergents_no_bounded_type.md) left open whether the blind digits could matter. They can, in an abstract rotation model. For every period q≥2 there exists an irrational θ such that, for uncountably many β∈(0,1) with β∉ℤθ+ℤ, **every** real zero-total q-mask has uniformly bounded mean-square block discrepancy (integrating over the starting phase). This is not pointwise bounded discrepancy, and does not identify the behavior of any named elliptic Berggren clock.

Let T act by translating by θ on the circle, α=qθ, and let s(x)={x}−1/2. Put W(T)=Σ_r w_r T^r with 0≤r<q and W(1)=0. A small positive approximation error δ=dα−b, with q|b and gcd(b,d)=1, gives an exact normalized interval:
    
    1_[1−δ,1) − δ = (I−T^(qd))s
                   = (I−T^q) Σ_(j=0)^(d−1) T^(qj)s.

At the rational clock θ₀=b/(qd), the orbit of T₀^q runs over every point of the d-grid: gcd(b,d)=1 and, because q|b, gcd(q,d)=1. Each T₀^r permutes that same grid since θ₀ has denominator d. Therefore W(T₀)ΣT₀^(qj)s=0. The transfer for the masked interval at the actual clock is

    h_δ = Σ_(j=0)^(d−1) Σ_r w_r (T^(qj+r)−T₀^(qj+r))s,
    ||h_δ||₂ ≤ (Σ_r |w_r|) d √δ.

Indeed the squared L² translation distance of s for displacement u between 0 and 1 is u(1−u), and all displacements here are shorter than δ. The estimate does not require any cancellation between these error terms.

Take α=[0;a₁,a₂,…] with all even-index a_(2k) positive multiples of q. The even convergent numerators are divisible by q by recurrence and their errors δ_k=d_(2k)α−b_(2k) are positive. Choose the following odd digits so large that d_(2k)√δ_k≤2^(−k) and that each δ_k is less than one quarter of its predecessor (for the latter compare the new upper bound with the preceding lower bound 1/(d_(2k−1)+d_(2k−2))). Also ensure Σδ_k<1. All bounds follow from the usual two-sided convergent error estimates. For every binary sequence form β=Σ ε_k δ_k. The terminal interval of length β is a disjoint union, up to endpoints, of successive translates of the selected intervals. The transfers converge absolutely in L²; the indicators converge in L² as well. Thus W(T)(1_[1−β,1)−β)=(I−T^q)h. The discrepancy over N full mask periods equals (I−T^(qN))h, uniformly bounded by 2||h||₂. Translation gives the result for any interval of length β. Superlacunarity makes distinct binary choices give distinct β, so only countably many need be discarded to avoid ℤθ+ℤ. The same α and β set work for all masks. In particular a proof about an actual Berggren angle cannot dispense with arithmetic merely because the mask is nonzero.

## 2. The older F=U+S labels actually predict different seam laws

Use the [archived ten-divisor decoder](https://github.com/eliottcassidy2000/math/blob/514285354e3a1799a0263b5833a766f01ebb2930/05-knowledge/results/trijection_reset_20261020/arithmetic.md#5-the-ten-letter-geometric-map-has-an-exact-symmetry-obstruction), not an arbitrary identification of ten points. It places the proper divisors of p²qr on the pairs of {0,P,Q,R,∞}. The nonsquarefree copy U* (the marked copy of primes in F=S+U) becomes {∞P,∞Q,∞R}, a three-edge star in K₅. Its complement is the squarefree class S. A different candidate with “three marks” is the triangle {PQ,QR,RP}; its three vertices in the Petersen graph are exactly the neighbors of the pair 0∞. Both sets are independent in the Petersen graph, but the star has no common neighbor there.

Apply the [nine-clock seam law](https://github.com/eliottcassidy2000/math/blob/514285354e3a1799a0263b5833a766f01ebb2930/research/paley-nine-petersen-seam-and-vertex-degree-laws.md). Conditional on the retained Petersen graph being connected, each of the five deleted pieces independently chooses one of six attachments. Its inside choices are the six pairs avoiding its symbol. Thus the U* landing count has law Bernoulli(1/2)+Bin(3,1/3) (one remaining summand identically zero), versus Bin(2,1/2)+Bin(3,1/6) for the triangle. Both have mean 3/2; the probabilities of no hit are 4/27 and 125/864 respectively. They do not agree even without conditioning: delete the crossing edges landing in the marked triple and take a Laplacian cofactor. The tree counts for star, triangle, and unrestricted graph are respectively 140017500, 137231325, and 7688671875. The bare divisor equality did not force any probabilities; the archived incidence map made the prediction.

There is a full signed version for the connected-Petersen event. For weights w on the ten retained pairs with Σw=0, let H be five-symbol versus pair incidence. The sum of attachment weights has variance

    (1/2)||w||² − (1/36)||Hw||².

Each retained pair appears in three of the five six-choice sets, giving the first term; the five means are the entries of −Hw/6. Since HHᵀ=3I+J, the variance is 5||w||²/12 on the four-dimensional zero-sum symbol range of Hᵀ, and ||w||²/2 on its five-dimensional orthogonal complement in the zero-sum pair space. Those are the same 4+5 spaces as in the unmarked crossing law, with different statistics. No nonzero zero-total mark becomes invisible on this seam, unlike the rotation construction.

### Exact cofactor recipe

Enumerate the pairs of {0,1,2,3,4,5}; add an edge iff the pairs are disjoint. Let symbol 5 define the deletion. To count zero hits, omit each edge from a pair containing 5 to a pair in the marked triple. Compute the determinant of any principal 14×14 minor of the resulting integer Laplacian, without renormalizing any degrees before deleting edges (the diagonal is the new degree). Star: 01,02,03. Triangle: 12,13,23. Unrestricted: empty triple. The three integer cofactors above were evaluated by fraction-free elimination.

The dictionary here is between *marked readouts and their kernels*: exact cancellation at a rational grid allows summable irrational perturbations in the rotation. On the Petersen seam the covariance is positive on every zero-total direction, while the two equal-size marks retain different higher statistics. Neither conclusion changes Gilbreath's status or completes the arithmetic analysis of the named Berggren twists.
