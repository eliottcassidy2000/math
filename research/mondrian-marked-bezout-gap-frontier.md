# The marked Bézout gap for the 24-tile Mondrian layout

**Result.** Prescribing the exact prime valuations of the two affine multipliers can destroy the gap-one frontier. One can compute the replacement gap explicitly and prove it governs the eventual best strict aspect ratio under a scale-product budget. This is about one fixed tiling, not about existence of other near-square layouts.

## Exact integer gap with local marks

The [primitive Mondrian dimensions and width collision test](https://github.com/eliottcassidy2000/numerology/blob/5e7986538f9851cb7635f40be7c8b89bbc4b7af1/24/mondrian-near-square-scale-and-mechanism-map.md) give sides 24am,24bn with a=672, b=275 and coprime a,b. Exclude exact squares for this question. Prescribe v_p(m)=i_p and v_p(n)=j_p for a finite set of primes. Write U_p=i_p+v_p(a), V_p=j_p+v_p(b), and d=am−bn. Define

    D = ∏ p^e_p,
    e_p = min(U_p,V_p) + 1_{p=2 and U_p=V_p}.

Then the smallest positive |d| on the marked lattice is **D**, and both signs attain it on unbounded progressions. Unequal U,V actually require v_p(d)=min(U,V). If they are equal the difference of two p-adic units can be any p-adic integer for odd p, and any even p-adic integer for p=2. Thus the displayed exponents give a necessary divisor. They give sufficiency for ±D too: unequal valuations are obtained by choosing the larger-valued summand first and deriving the other from d. At equal valuations cancel the common prime power, and choose a residue avoiding 0 and the one other forbidden residue mod p. For p=2, d after cancellation is even, so the two exclusions coincide. In each case enforce enough finite digits to ensure the exact summand valuations.

To glue these assignments, find any integer solution (m₀,n₀) of am−bn=d, possible by coprimality. Its integer solutions are (m₀+bt,n₀+at). For each p the local solutions are parametrized by exactly that same line over Z_p, because at least one of a,b is a unit there. The chosen local exact valuation conditions therefore produce at least one congruence class of t mod a power of p. CRT combines them and large positive t makes both multipliers positive. There are only finitely many forbidden aspect slopes for this tiling (squares and rotated copies, including i=j in the width-product test). On any nonzero gap line, n/m tends monotonically to a/b and meets each forbidden slope at most once. Deleting those finitely many points does not destroy the progression tail.

## It is eventually the aspect optimum, not just a possible seam

Let B bound mn and minimize the longer-to-shorter ratio R>1 over valid marked rescalings of this fixed pattern. For gap |d|=D, put s=min(am,bn). Then mn=s(s+D)/(ab) and R=1+D/s, so use the largest allowed s below the positive solution of s(s+D)=abB. A retained arithmetic progression has fixed step in s, giving s=√(abB)+O(1). Every other gap satisfies |d|≥2D and s≤√(abB), so none can compete when B is large enough. Consequently both marked ±D families suffice for all large B and

    R_min(B) = 1 + D/√(abB) + O(B^(−1)).

When a small product is actually required, retain the discrete collision test; the eventual claim alone cannot certify the initial frontier.

For a=672,b=275, mark m odd and mark v₂(n) respectively 0,4,5. The minimum gaps are **1,16,64**. Witnesses (133,325), (203,496), (13,32), respectively, have am−bn=+1,+16,−64 and pass the width-product test. The gap 64, not 32, comes from subtracting two odd parts at the equal-valuation seam. For this last pair the aspect ratio is 275/273, so it also gives a concrete near-square witness, not just a local solvability assertion.

## Connections and scope

The [aspect-window concept](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/mondrian-marked-aspect-window-and-balanced-divisors.md) uses a marked window to expose factors for the 42-tile profile. Here it is the prime-side allocation that controls the first nonzero error around the square diagonal. The [square-ladder exact layer law](https://github.com/eliottcassidy2000/math/blob/2c19427d3b656a2df6f8338b4cb73e54410ec5d3/research/mondrian-square-ladder-exact-critical-layer-law.md) also retains prime valuations, but treats the tile count as varying and counts denominator layers, rather than fixing the layout and altering the aspect. The [Fibonacci determinant-sign comparison](https://github.com/eliottcassidy2000/math/blob/020dcabbc1ec278a8722ebf1c97ee6c49008bfe0/research/first-42-divisor-clock-fibonacci-full-period.md) reminds us to solve both signed congruences before folding the observable. No claim about Collatz, the prime-difference wall, or factoring complexity follows.
