# Uniform carry and no-slow-escape on both signed Collatz rails

The [grounded suffix joins](https://github.com/eliottcassidy2000/math/blob/3db6e90ac4a3f326306c5349f7b0cf2535cea2c4/research/heraclitus_collatz_grounded_suffix_joins_both_signed_rails.md) give the same finite parity compatibility on the 3x+1 and 3x−1 rails. The [positive carry theorem](https://github.com/eliottcassidy2000/math/blob/6a572fbe68814813b3e8cff070ce777184835004/research/collatz-summable-carry-and-record-growth-of-escaping-orbits.md) transfers to both signs, with a different criterion at the crossing. In fact all the estimates below work for a fixed odd additive constant b, on any segment of T_b confined to positive integers. The map is x/2 on even x, (3x+b)/2 on odd x. Constants may depend on b but not on the seed or segment length.

## The shared entropy exponent

Let α=log₃2, H=H₂(α)=0.949955527188…, κ=log₃(α/(1−α)), and B=κ/H−3/2. On either rail a row of k parity bits still names exactly one residue modulo 2^k: on a known k-bit cylinder the shift by 2^k changes the kth iterate by the odd number 3^s, so the next parity picks exactly one lift. Also the signed affine remainder satisfies

    |T_b^j(y) − (3^S_j/2^j)y| ≤ |b| ((3/2)^j − 1).
This follows by induction from the multiplier at most 3/2 and new additive term at most |b|/2.

These are exactly the inputs to the [weighted ballot thin-orbit bound](https://github.com/eliottcassidy2000/math/blob/7b38a14cd16502c890e604edbd7fc6f373cb99cd/research/collatz-thin-orbit-logarithmic-ballot-improvement.md). To check the only sign-sensitive step: take k=floor(log₂X), L=d(log X)^(1/H), and discard the final k source indices. A source y≤X with a successor below y/L in the first k steps charges that landing, at most k sources per landing index. Otherwise, if y≥2|b|L(3/2)^k, the affine error bound forces every prefix coefficient to be at least 1/(2L), irrespective of the sign of b. The same tilted ballot count gives O(X^H (log X)^B log log X) noncharged vertices; the discarded small vertices obey the same bound. The identical recurrence absorbs kN(X/L) on choosing d large. Thus on any nonrepeating segment, uniformly,

    N(X) = O_b(X^H (log X)^B log log X).

## The normalized height and its actual limit

Write p_i=3^(S_i)/2^i and A_i=x_i/p_i. Its exact odd-step ratio is 1+b/(3x_i), and at an even step it is one. Summing reciprocal visits by dyadic shells using the bound above gives, for any nonrepeating portion wholly above Y with Y≥2|b|+2,

    |log(A_j/A_i)| ≤ O_b(Y^(H−1) (log Y)^B log log Y).
For the finitely many smaller positive x_i that can occur on a nonrepeating segment, each admissible ratio is positive with a bounded logarithm depending on b. Hence A_i stays between c_b n and C_b n on the entire segment. For an infinite nonrepeating positive orbit the actual heights tend to infinity. The normalized height is monotone with the sign of b, so it converges to a finite positive A∞, with the same quantitative tail bound using Y=min_{j≥i}x_j. In particular p_i→∞, and therefore **any escaping orbit on either rail has a tail beginning at a global minimum of its coefficient multiplier**. Every coefficient prefix on that tail is noncontracting.

Applying the same thin count to the first T vertices of any escaping orbit gives record multiplier at least a seed-dependent constant times

    T^(1/H) (log T)^(−B/H) (log log T)^(−1/H).
The exponent 1/H=1.0526808586… is shared across both signs.

## What the sign changes at a marked crossing

For b<0, any p_i<1 already gives x_i<n, because A_i≤n. For b>0, the carry can delay the drop; the taper bound applies while the segment is nonrepeating and remains above the seed. So agreement of the finite parity banks does **not** make their first-drop certificates identical. The same asymmetry appears on a positive cycle with some odd steps: since A returns with the opposite coefficient factor, a plus cycle must have block multiplier below one, and a minus cycle must have block multiplier above one. No conclusion here excludes escape or additional cycles on either rail.

### A coefficient-only criterion for boundedness on the plus rail

For b>0, **every positive orbit is bounded if and only if every positive seed has some contracting coefficient prefix**. In the bounded direction the actual orbit eventually cycles, and that cycle's block coefficient is strictly below one by the positive affine term. Repeating it eventually makes the whole prefix coefficient less than one, even for a seed not on the cycle. In the other direction an escaping orbit would have a coefficient-survivor tail by the finite-minimum argument above. This contradicts the universal prefix assertion. Thus proving the universal assertion would settle boundedness even if a first coefficient contraction were sometimes too small to give a first drop. Excluding nontrivial bounded cycles would still be necessary.

The sign is essential: the bounded minus orbit 5→7→10→5 has coefficient multiplier 9/8 each lap and all its prefix coefficients starting at 5 are at least one. That example prevents transfer of the boundedness-to-crossing implication to the minus rail, despite identical finite signed parity-bank compatibility.
