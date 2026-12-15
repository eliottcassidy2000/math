# The common odd-prime obstruction fails at 43, even for exact moments

In the [odd-prime unmarked-width calculation](https://github.com/eliottcassidy2000/math/blob/e91aa4a3aabb096db58f2feabbec8e07af56e8f5/research/weil_roth_odd_prime_unmarked_width_sharp_through_thirteen.md), the target
    
    P_j=0 (1≤j≤p−2),  P_(p−1)=−p,  P_p=p−2p²
    
excludes p² inputs at p=3,5,7,11,13. The same target **does not obstruct** p² inputs for p=43. It can be lifted to these exact p-adic moments, not merely the precisions in that calculation. This does not settle the uniform arbitrary-target width at 43; a different target may still require p²+1.

## A seed with exactly two missing residues

In Weil's notation put k_s=1 except k_0=k_10=0 and k_27=3; there are p k_s copies of residue s. Here Σ s k_s≡2·27−10=1 mod 43, as needed. The two missing tests are
    
    2·27^43−10^43 ≡ 1−43 mod 43²,
    2·17^43−(−10)^43 ≡ 1−43 mod 43².
    
For example the powers at 27,17,10,−10 mod 1,849 are respectively 1,446,361,1,085,764; both results reduce to 1,807. The complete uniform sum of shifted pth powers cancels mod p² by pairing opposite residues. Thus the finite target tests all pass. Searching only this two-hole family finds further examples at 47,61,101,103 and many other primes; 43 is the first hit in this restricted family, not a claim about all families at intervening primes.

## How to lift a singular finite seed

Let p≥7 and suppose all occupied classes of a seed have at least seven entries, at most p/2 classes are missing, and the first finite normalized moment test passes. Write each input at class s as s+p h. Normalize moment changes relative to the seed by dividing moment j<p by p and the top moment p by p². The individual change is
    
    v_s h + p·(v'_s/2) h² mod p²,
    v_s=(1,2s,…,(p−1)s^(p−2),s^(p−1)).
    
Here v'_s is the derivative of the vector polynomial before evaluation. The omitted terms are multiples of p² by binomial expansion, including the last pure pth power term since p≥7. The first finite test means that the normalized target mod p is a combination of the v_s for occupied s. Fix an integer representative l_s of the resulting required sum of h at each occupied s.

Choose as many occupied classes to double as there are missing classes. The p columns made of v_s at all occupied s and v'_s at the doubled classes are a basis over F_p: the transpose is confluent evaluation of all degree <p polynomials, up to invertible diagonal scaling, and a polynomial in the kernel would have at least p roots counted with multiplicity. To choose the next normalized digit, solve for the p coefficients in this basis. Its v_s component is obtained by adding p times an integer to a single entry's h in class s. Its v'_s/2 component is obtained by setting the sum of h² mod p in each doubled class while keeping sum h exactly l_s. The latter is unrestricted: use h values
    
    l_s, 1,−1, a,−a, b,−b
    
and pad with zeros. Every residue is a sum of two squares in F_p, since the set of squares and its translate-reflection each have (p+1)/2 elements and must meet. Thus choose a,b as needed. This also guarantees a named pair with distinct h mod p, the entries 1 and −1. The two adjustments are compatible; the p-step change to the single h leaves its square sum unaltered mod p.

After this finite repair, make a further change of p² times a variable to a single h in each occupied class. In each doubled class also move its named distinct pair by +p times and −p times a common variable. Divide the new normalized output changes by p². Modulo p this map is linear: the singles give the columns v_s, the paired changes give (h_a−h_b)v'_s, and each multiplier is a unit. All higher power terms are integral and vanish mod p. Unit multivariable Hensel now fits the exact remaining target. At p=43 choose any two occupied classes for the doubled classes, so the criterion applies directly.

The [same-chart odd-prime upper bound](https://github.com/eliottcassidy2000/math/blob/ba7b65bf5ea30c0939d62e6f6aa254b853bc3f13/research/roth_odd_prime_power_sum_full_residue_marked_chart_20261215.md), [refine-unsplit-residue atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/d474e72d4dca6d700c4efec197ec1cf006b93ba4/abstract-concepts/refine-an-unsplit-residue-before-lifting.md), and [factorial precision atlas](https://github.com/eliottcassidy2000/abstract-structures/commit/c6ac23d6fade19e1135dad09d384794c5abb2daa) distinguish this kind of support repair from adding a missing residue. Here the lost direction comes back as a derivative *within* an occupied residue, at the next precision. No claim about admissibility of such a move in the released Roth problem follows.
