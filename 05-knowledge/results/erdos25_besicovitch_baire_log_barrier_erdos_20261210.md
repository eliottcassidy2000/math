# Erdős #25: ordinary oscillation is generic in a block example, but the log burst pays a prime cost

2026-12-10. **Status: proved** ordinary-density example and a barrier for a specific logarithmic counterexample strategy. Not a solution or counterexample to logarithmic [Erdős #25](https://conjectures.io/problems/erdos25-erdos-25).

## 1. A Besicovitch-type block sieve with sharp generic ordinary oscillation

For any ε>0 one can choose a set of moduli D equal to a union of disjoint complete integer bands (Y_j,K_jY_j], with integers K_j→∞, so that its union-of-multiples Haar mass W lies in (0,ε). For a fixed K the mass of the multiples of the generators in (Y,KY] tends to zero as Y→∞: cover the band by finitely many dyadic subbands and apply the upper bound in [Ford's divisor-interval theorem](https://annals.math.princeton.edu/2008/168-2/p01) to each. For a fixed finite generator band its Haar mass is its ordinary density, so the theorem can be applied by letting the counting cutoff tend to infinity with that band held fixed. Choose Y_j large enough that its band's mass is at most ε·2^(−j−1), as well as large enough to make the bands disjoint. We can also require Σ_j 1/log Y_j<∞.

At center zero and cutoff X_j=K_jY_j, all n∈(Y_j,X_j] are hit by their own modulus n. Their ordinary mass is 1−1/K_j+o(1). Hence the uniform ordinary limsup over centers is 1. The [Baire translate theorem](erdos25_baire_uniform_shift_erdos_20261210.md) gives a dense G-delta of coherent profinite shifts whose ordinary liminf is exactly W and limsup exactly 1, although Haar-almost every shift has ordinary density W. There is no logical contradiction: the two types of genericity are different. This uses the classical interval-of-divisors mechanism to make ordinary-density failure as large as possible in the new translate dichotomy.

## 2. A complete band cannot buy a direct logarithmic excess

Let 2≤Y<Z. For any residue assignments among a sieve that contains every modulus in (Y,Z], its undelayed Haar union has mass at least

    1−Π_{Y<p≤Z}(1−1/p)
      = 1−log Y/log Z + O(1/log Y).

The first step uses only the prime moduli in the band: their chosen singleton residues are independent under Haar by CRT. The second follows from the Mertens estimate (for example [Ford's elementary proof paper, equation (1.2)](https://ford126.web.illinois.edu/wwwpapers/hxy2y.pdf#page=2)) and the bounded sum of squared prime reciprocals in the tail.

But the entire band of n at cutoff Z contains normalized harmonic mass only

    (1/log Z) Σ_{Y<n≤Z} 1/n = 1−log Y/log Z + O(1/(Y log Z)).

In particular a complete-band construction can make the direct hit burst large on the *natural* scale even at arbitrarily small Haar cost. To give that same direct burst positive log mass, it must already pay at least that much Haar cost. This says nothing about excess from the older period translates or from a sparse selection of moduli inside the interval.

## 3. The barrier also aggregates over sparse full bands

For disjoint completed or cutoff-truncated bands, put (a_i,b_i]=(log Y_i,log Z_i] and let ℓ_i=b_i−a_i, sorted so b_i≤a_(i+1). For T≥max b_i,

    Π_i a_i/b_i ≤ 1−(Σ_i ℓ_i)/T.

Indeed if the product through the previous band is at most 1−S/b_(i−1), it is also at most 1−S/a_i; multiplying by a_i/b_i gives exactly 1−(S+ℓ_i)/b_i. Empty bands do nothing. Apply this to the prime product in all bands past an index J, truncating the final one at X and using T=log X. Product approximation errors telescope and are O(Σ_{i≥J}1/log Y_i), since both the exact products and target factors are in [0,1]. The harmonic discretization errors also tend to zero after normalization. For Σ1/log Y_i<∞, take J→∞ after X→∞; the contributions of the first finitely many bands to the direct hit mass vanish. Thus the **entire** self-activation footprint of such a union of full bands has upper logarithmic mass no larger than the undelayed Haar mass, even when aggregating many bands. This explains why the simple ordinary extremizer does not transfer to the logarithmic strategy.

The structural distinction is between a fresh block of self-activations and the already-present independent prime coordinates that finance its log mass. The [terminal activation cap](erdos25_adaptive_rounding_obstruction_erdos_20261210.md) measures the first, whereas the prime product measures the second; keeping both contrasts is in the spirit of the [historical tournament inactive-coordinate damping](https://github.com/eliottcassidy2000/math/commit/2b37d179160697162a78212776f405f290a774de). The mathematical dependencies are the translate dichotomy, Ford's theorem and the Mertens estimate, not a tournament result.
