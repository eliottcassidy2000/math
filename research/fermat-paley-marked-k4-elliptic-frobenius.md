# One marked tournament tiling statistic recovers a local elliptic Frobenius trace

## Statement

Let q be an odd prime power with q ≡ 3 (mod 4). Write χ for its quadratic character, extended by χ(0)=0. In the Paley tournament direct u → v when χ(v−u)=1. Mark three distinct vertices r₁,r₂,r₃. For each other vertex x put sᵢ(x)=χ(x−rᵢ). This gives eight marked K₄ extensions of the fixed triangle. Let N(s) count the extensions with sign triple s.

Let E be the smooth projective curve y²=∏ᵢ(x−rᵢ), and a_q=q+1−#E(F_q). Then

    a_q = −Σ_s (s₁s₂s₃)N(s).

This is an integer imbalance between the two XOR classes of the three marked arcs, not the parity of a point count. In fact all proper marginals of N are fixed by q and the arrows of the marked triangle. The trace is its only Walsh coefficient not already fixed by this information.

## Exact inversion

For i=1,2,3 let Mᵢ=−Σ_{j≠i}χ(rⱼ−rᵢ). For each i<j and remaining k let Mᵢⱼ=−1−χ(rₖ−rᵢ)χ(rₖ−rⱼ). Then

    8N(s) = q−3 + ΣᵢsᵢMᵢ + Σ_{i<j}sᵢsⱼMᵢⱼ − a_q s₁s₂s₃.

Proof. The constant Walsh coefficient is q−3. The full single-character sum is zero. Deleting the three anchors yields Mᵢ. The full pair sum is −1: on x≠rⱼ, substitute u=(x−rᵢ)/(x−rⱼ), a bijection onto the field with 1 omitted, and use χ((x−rᵢ)(x−rⱼ))=χ(u). Deleting the remaining anchor gives Mᵢⱼ. The full triple sum is the negative trace because each x supplies 1+χ(∏ᵢ(x−rᵢ)) points and there is one point at infinity. At the three roots the triple contribution is zero. Expand ∏ᵢ(1+sᵢsᵢ(x))/8 to recover N(s).

If the marked triangle is cyclic, all the single and pair moments vanish, so N(s)=(q−3−a_q∏sᵢ)/8. If it is transitive, the single moments sum to zero and the three pair moments sum to −4. Consequently the count of common out-neighbors alone determines the trace given the triangle type:

    a_q = q−3−8N(+++)  (cyclic)
    a_q = q−7−8N(+++)  (transitive).

Thus the marked triangle alone fixes the trace mod 8, but generally not as an integer. A difference in trace has to move population in the alternating eight-cell pattern. This is exactly the direction annihilated by every two-coordinate marginal, as can also be seen by independently summing each sign.

## Concrete separation

Over F₁₉, mark (0,1,2) or (0,1,8). In both cases 0→1→λ→0. For λ=2 all eight extensions have count 2, yielding trace 0 and 20 points. For λ=8 the counts are 3 on sign-product +1 and 1 on sign-product −1, yielding trace −8 and 28 points. Every one- and two-arc marginal is identical. These two examples differ even in absolute trace, so forgetting the missing coordinate is not merely forgetting twist sign. The formula and trace congruence were also checked by direct enumeration for all 3,044 pairs (prime p<250 with p≡3 mod 4, λ≠0,1) on the Legendre chart.

## What transfers

- The [marked K₄ XOR atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/3892ebc2c31225c518c810a7a833eae3430d3763/abstract-concepts/marked-k4-xor-and-gilbreath-even-block-restart.md) already distinguishes XOR from integer height. Here the integer lift of XOR is the difference of the two *population counts*. The single/pair-arrow projections genuinely lose it.
- At a good prime p≡3 mod 4 at which the cubic splits, the histogram gives the good Euler denominator 1−a_p T+pT². This is a local reformulation, not the BSD equality between analytic and rational rank. Nonsplit primes, primes of the other congruence class, bad factors, and the global comparison to rational points are not supplied by this chart. In particular there is no verified inference here from tournament tilings to the rank claimed in the linked December 19 manuscript.
- [Sutherland, MIT 18.783, Point counting](https://math.mit.edu/classes/18.783/2013/LectureNotes8.pdf) gives the standard quadratic-character point count underlying the dictionary. The proof above does not use the rank manuscript.

## Next question

Look for a symmetry-preserving way to project an extension-field marked tournament down to the base field while retaining the signed trace. An unsigned sum over Frobenius orbits cannot be taken as the base-field point count: the orbit lengths and the quadratic character on the base field have to be accounted for.
