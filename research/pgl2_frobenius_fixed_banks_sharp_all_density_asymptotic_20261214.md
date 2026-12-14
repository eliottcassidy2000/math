# Sharp density asymptotic for projective Frobenius invariance

Let N=q²+1, let k/N=α stay in a compact subinterval of (0,1), and let R(q,k) be the fraction of PGL₂(F_(q²))-orbits of k-subsets fixed by quadratic Frobenius. Put z=√(α/(1−α)), ρ=z/(1+z), and H(α)=−α log α−(1−α) log(1−α). In **every characteristic**, uniformly for such α,

    R(q,k) ∼ [q(q²+1)/√2]
               × exp{−N H(α)/2
                      +(q+1) log[(1+z)/√(1+z²)]
                      −(ρ−α)²/[4α(1−α)]}.

Thus the middle-size prefactor from [Euler's calculation](https://github.com/eliottcassidy2000/abstract-structures/blob/7980acf5cab67dabe70968a8ed6dec8b620a9d4b/cards/marked-ray-escape/frobenius-orbit-asymptotics.md) extends to arbitrary positive densities, but away from the middle the q+1 fixed points shift the saddle by a full standard deviation. This refines the [exponential-scale answer](https://github.com/eliottcassidy2000/math/blob/2b15158792bfcac6b946a70b7cf25defecac0205/research/projective_subset_frobenius_even_square_fields_coset_closed_census_20261214.md).

## Dominant families

The untwisted Burnside average is asymptotic to binom(N,k)/|G|: every nonidentity element has at most two fixed points and all other cycles have length at least two. At the ordinary saddle α/(1−α), replace every per-site cycle factor by the length-two factor, which is strictly below the length-one factor. This exponential saving beats |G|.

By the [all-field cycle index](https://github.com/eliottcassidy2000/math/blob/8e8dc747f0a547afff07898e8a53aab2653e2462/research/pgl2_quadratic_frobenius_coset_cycle_index_all_fields_20261214.md), pure Frobenius contributes F(t)=(1+t)^a(1+t²)^b, with a=q+1 and b=(q²−q)/2, weighted by 1/[q(q²−1)]. Every other coset type has at most two sites in cycles shorter than three. At z the per-site factor (1+z^j)^(1/j) strictly decreases in j (it is the ℓ^j norm of (1,z)), so the resulting exponential saving beats the polynomial number of classes and their weights. The coefficient estimate below justifies the lower bound needed for this comparison.

## The parity correction and displaced local central limit

Let X∼Bin(a,ρ) and Y∼Bin(b,α) be independent. Exponential tilting gives [t^k]F = z^(−k)F(z) Pr(X+2Y=k). For typical X, |X−aρ|=o(q) (e.g. at most q^(2/3)), and the displacement of Y's target from its mean is a(α−ρ)/2+o(q). The binomial local limit theorem, or Stirling's formula uniformly in this range, gives

    Pr(Y=(k−X)/2) ∼ (2π b α(1−α))^(−1/2)
                    exp[−a²(ρ−α)²/(8b α(1−α))]

provided X and k have the same parity. The mass of admissible parity tends to one half by the identity E[(-1)^X]=(1−2ρ)^a. Tails for X lose o(1) probability and each Y point mass is O(1/q), so they are negligible at the target scale. Consequently Pr(X+2Y=k) is asymptotic to half the displayed expression. This is the parity loss, separate from the Gaussian displacement.

Now z^(−k)F(z)=exp(NH(α)/2)·[(1+z)/√(1+z²)]^a, whereas binom(N,k)∼exp(NH(α))/√(2πNα(1−α)). Their local prefactors divide to √(N/b)/2→1/√2; the exponential local correction has a²/(8b)→1/4. The ratio of group weights is |PGL₂(F_(q²))|/|PGL₂(F_q)|=q(q²+1). This proves the stated formula, including near-middle k=floor(N/2).

The result concerns the distribution of projective orbit classes, not the density of exceptional five-phase registrations inside any particular marked hit law.
