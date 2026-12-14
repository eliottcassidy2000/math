# Every extension degree has a sparse Frobenius birthday scale

The [fixed-bank result](https://github.com/eliottcassidy2000/math/blob/30d70c1ffea8ad6616cf726b093a92b620504afe/research/hardy_pgl2_shintani_cycle_index_and_frobenius_stable_density_20261214.md) counts permutations of bounded order. Extend the [quadratic birthday correction](https://github.com/eliottcassidy2000/math/blob/580ebc182812f8f51592e70e8ba3c15d640a6b4d/research/projective_quadratic_frobenius_sparse_involution_birthday_correction_20261214.md) to any fixed extension degree d≥2 and all characteristics. On the projective line over F_(q^d), let F_k/N_k be the fraction of projective k-subset classes fixed by q-power Frobenius, and let T_(k,d) count permutations on k letters all of whose cycle lengths divide d. If k≥5 and k/q^(d/2)→β<∞, then

    F_k/N_k ~ T_(k,d) · q^(−(d−1)(k−3)) · exp(C_d(β)),

where

    C_d(β) = β²/2
             − (1/2) Σ_(l|d) β^(2l/d)/l
             − Σ_(l|d, l even) β^(l/d)/l.

The first sum counts finite-supply collisions in each orbit length separately. The second counts shortages of cycles from their index-two subfields. At d=2 this is β²/4−β; at d=3 it is β²/3−β^(2/3)/2. The formula counts stable classes rather than descended charts.

## Dominant classes for every growing size on this scale

With Q=q^d, the ordinary average is dominated by identity and the twisted average by pure Frobenius. For bounded k≥5 this dominance is in the linked fixed-bank theorem. To cover k growing with q, use the [all-degree twisted fixed-power census](https://github.com/eliottcassidy2000/math/blob/53aeaf1e3e86dd351a49df7badd1a1c0f775fb3a/research/pgl2_frobenius_coset_all_extension_degrees_cycle_read_20261214.md).

Let b≥2 be the order of a nonidentity norm class. Outside its at most two invariant eigenlines, a twisted cycle of length l has l dividing db and b dividing l/gcd(l,d), since all such points must satisfy the first branch of the fixed-power formula. Set a=gcd(l,d). Because l/a divides db/a and is coprime to d/a, it divides b, and therefore l=ab. Its multiplicity is at most q^a+1. Evaluate the fixed-subset polynomial at z=(k/(Q+1))^(1/(2d)); the sum over such cycles in its logarithm is O_d(k), because q^a z^(ab)≤k^(a/d), and a only ranges over divisors of d. The possible eigenline cycles add a bounded factor. Thus every nonpure twisted coefficient is ≤exp((k/(2d))log((Q+1)/k)+O_d(k)).

The pure coefficient is at least the contribution that uses floor(k/d) exact d-cycles and k mod d singleton sites. Its log is at least (k/d)log(Q/k)−O_d(k+log q). The two rates are separated by more than the polynomial coset weights for k→∞ and k=O(q^(d/2)). The ordinary comparison is analogous: nonidentity elements have ≤2 fixed points and all other cycles length at least two, so their rate is at most (k/2)log(Q/k)+O(k), whereas identity has log coefficient k log(Q/k)+O(k). This proves dominance on the claimed scale.

## Conditioned Poisson cycle counts and separate shortages

Let M_l be the number of pure Frobenius cycles of length l|d. For l>1, l M_l=Σ_(j|l) μ(l/j)q^j, and M_1=q+1. The coefficient of ∏_(l|d)(1+z^l)^M_l, divided by q^k T_(k,d)/k!, is exactly the expectation over a uniform allowed permutation with cycle counts J_l of

    ∏_(l|d) (M_l)_(J_l) / (q^l/l)^(J_l).

When k→∞, J_l/(k^(l/d)/l)→1 in probability for every l|d. To prove this, choose t>0 with Σ_(l|d)t^l=k. The law of J is the law of independent Poisson counts of means t^l/l conditioned on Σ lJ_l=k, by the cycle enumeration formula. The conditioning event has probability at least an inverse polynomial in k: round each mean to an integer and adjust the l=1 count by a bounded amount to meet k exactly, then apply Stirling to the point mass. Since t∼k^(1/d), ordinary exponential Poisson concentration persists under the conditioning. If k is bounded, the correction reduces directly to one.

Now J_l/q^(l/2)→β^(l/d)/l. For even l the relative loss in M_l compared with q^l/l begins with −q^(−l/2), because the biggest proper divisor is l/2; for odd l>1 it is o(q^(−l/2)). The +1 singleton term has vanishing logarithmic effect. In the product, the size shortage therefore contributes −Σ_(even l)β^(l/d)/l, and the falling-factorial collision contributes −(1/2)Σ_l β^(2l/d)/l, from J_l(J_l−1)/(2M_l). The remainder tends to zero on the typical events. The product is uniformly bounded: M_l≤q^l/l for l>1, and (q+1)_(J_1)/q^(J_1) is at most (q+1)/q (only its first factor exceeds one). Thus the convergence passes to the expectation. In the ordinary coefficient, binom(Q+1,k)/(Q^k/k!)→exp(−β²/2). Lastly the group-order ratio is asymptotic to q^(3d−3). Combining the factors gives C_d(β).
