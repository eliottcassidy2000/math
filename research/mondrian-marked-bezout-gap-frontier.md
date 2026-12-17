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

## Sharp onset for the odd / valuation-five mark: B = 704,544

The exact gap spectrum was also obtained in parallel in [this proof](https://github.com/eliottcassidy2000/each-problem/blob/d6a61651a1d2e08641629a907259c24692fb2fdf/mondrian/exact-side-gap-with-prescribed-axis-valuations.md); the finite-budget reversal was observed in [this note](https://github.com/eliottcassidy2000/math/blob/3dd232bb893c9023e99db6f252c5bb3a2e96f1ca/research/mondrian-bezout-frontier-prescribed-prime-valuations.md). Here is a sharp permanent onset for that example, without searching through all the budgets.

With m odd and v₂(n)=5, the positive |d|=64 solutions in order within each sign come from (13,32) and (537,1312), respectively, by adding t(550,1344), t≥0. This follows by solving 672m−275n=±64 and then enforcing the stated valuations. The next point of the first progression is (563,1376). The three products are **416, 704544, 774688**. Their shorter normalized sides are respectively 8736, 360800, 378336. At B=704543 only (13,32) is affordable among the gap-64 solutions; the legal (511,1248) already fits and is closer, since its gap is 192 but its shorter side is 343200>3·8736.

For 704544≤B<774688 use (537,1312): its shorter side 360800 exceeds √(abB)/2, so it beats every |d|≥128. From 774688 onward, use the last affordable point on the progression from (563,1376). If its shorter side is s, the next shorter side is s+369600. Since B precedes that next point,
`√(abB)<√((s+369600)(s+369664))<s+369632<2s`.
This again beats every |d|≥128. There is no obstruction along this tail: the smallest excess aspect R−1 among all forbidden ratios, including square tiles, is 1/3024, attained by tiles 4 and 9. The chosen gap-64 tail is always strictly closer.

The finite checks use the published widths w, indexed from 1, and A=4435200. For each 1≤i≤j≤24 set P=275 w_i w_j and Q=672 A. Then the forbidden slope's excess is |P−Q|/min(P,Q). Integer cross-multiplication gives 3024|P−Q|≥min(P,Q), with equality at (4,9). The four named multiplier pairs satisfy m w_i w_j≠nA for every i≤j. These checks plus the progression give a sharp onset: isolated earlier budgets can favor the minimum gap, but **704544** is the first budget from which it always wins.
