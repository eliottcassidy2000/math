# A projective split counts exactly two cyclic centroid orbits, except one harmonic seam

This combines the [projective quartet analysis at 23](https://github.com/eliottcassidy2000/math/commit/44a41c7272dbb25c24ca5bc8172757f23e3f80d9) with [the centroid comparison at 103 and 107](https://github.com/eliottcassidy2000/math/commit/0b54b0b4daf2771bf672c0ae473e8ea2b4fb80f1). For a prime p>3 with p≡3 mod4, let S count unordered PGL₂ quartet orbits on P¹(F_p) that split into two PSL₂ orbits. Let C count the cyclic Paley triple orbits centered at zero under the square multipliers. Then
C = 2S + h,   h=1_(p≡3 mod8).
In particular the former 10-versus-9 discrepancy at 103 and 107 is precisely **five projective splits versus four plus one nonsplitting harmonic seam**.

## Marked-pivot bijection

Normalize a quartet to {∞,0,1,λ}. The two generating double transpositions are x↦λ/x and x↦(x−λ)/(x−1), with determinants −λ and λ−1. The fixed-pivot triangle on 0,1,λ is cyclic exactly when χ(−λ)=χ(λ−1)=+1, since 0→1 and the other two cyclic arrows are 1→λ and λ→0. Equivalently the canonical Klein-four subgroup of the quartet stabilizer lies in PSL₂. This condition is independent of affine normalization: the sign character on the stabilizer is unchanged by conjugacy; a nonsquare coordinate determinant simply reverses all tournament arrows.

Each quartet's canonical Klein-four group acts regularly on its four points, by the three double transpositions. If it lies in PSL₂, then every PSL₂ class of the quartet gives **one** orbit after marking a point as ∞, under the PSL₂ stabilizer of ∞. Indeed any relabeling between two anchored copies can be followed by a symmetry in that Klein group to restore the named pivot. That point stabilizer is the square-affine group. By translation to centroid zero its triple orbits are exactly the H-orbits defining C. Thus qualifying split quartets give two cyclic centroid orbits, and qualifying nonsplit quartets give one.

For an ordinary cross-ratio orbit the stabilizer is exactly the Klein four, so every qualifying ordinary quartet splits. The exceptional harmonic orbit has λ∈{−1,2,1/2}; it has an extra nonsquare determinant symmetry x↦−x in the λ=−1 chart, and qualifies exactly when χ(2)=−1, i.e. h=1. The exceptional equianharmonic orbit exists exactly when p≡7 mod12; its λ roots of λ²−λ+1=0 have order six and are nonsquares, and 1−λ=λ⁻¹. Therefore it qualifies; its extra symmetry has order three (the stabilizer is A₄), so the determinant sign remains square on the whole stabilizer. It splits. This proves C=2S+h.

## Closed counts and exact examples

Put e=1_(p≡7 mod12). The number of qualifying λ is (p+1)/4, because summing (1−χλ)(1−χ(1−λ))/4 outside 0,1 gives that value using Σχ(λ(1−λ))=1. Ordinary anharmonic orbits have size six, the harmonic orbit size three, and the equianharmonic orbit size two. Thus
S=((p+1)/4−3h−2e)/6+e = (p+1−12h+16e)/24.
The total number of PGL₂ quartet orbits is (p+1+4e)/6, and PSL₂ has exactly S more.

For p=23: (PGL₂ orbits, PSL₂ orbits, cyclic centroid orbits)=(4,5,2).
For p=103: (18,23,10).
For p=107: (18,22,9).

This gives an actual dictionary between a projective determinant obstruction and the tournament orientation in a marked affine chart. It does not convert a projective stabilizer or a Paley triangle into an unrestricted ordinal partition proof.
