# Joint tests for the two nonsplit Paley blind phases

December 10, 2026. This refines [Hadamard's nonsplit power ladder](wang_nonsplit_gaussian_power_ladder_20261210/README.md). The two reciprocal pairs of quartic roots have explicit joint tests. They can both survive the first proper-extension power test, so that test does not always select one phase. These are local statements, not Paley permanents at the listed primes.

Assume an odd prime ℓ≡1 mod 24 and that the bare test passes, i.e. 1+√3 is a square (equivalently 1−√3 is). Fix r²=3, h²=2, and a=(r+1)/h. Then a⁻¹=(r−1)/h, a²=2+r, a⁻²=2−r. The blind polynomial
    R(z)=z⁴−12z³−10z²−12z+1
has reciprocal pairs with traces t±=6±4r. Both pairs consist of squares: if z+z⁻¹=t+, then a square root w of z can be taken with w+w⁻¹=2a, since t++2=4a², and likewise for a⁻¹ on the other branch. More explicitly, from any split z≠−1 the identity (z+1)²/z=t+2 extracts its square root exactly when t+2 is square.

## First proper-extension test

Write χ for the square character. The signs
    ε+ = χ(2+2a),      ε− = χ(2+2a⁻¹)
tell whether the respective reciprocal pair lies in the fourth-power subgroup. Indeed apply the same identity to w with trace 2a or 2a⁻¹; replacing w by −w does not change its square class because −1 is a square. The individual signs are nonzero and the choice of h cannot change the result; the choice of r can interchange the two branches. Their product simplifies to
    ε+ ε− = χ(2+√6),    √6=hr,
because (2+2a)(2+2/a)=4(2+a+a⁻¹)=4(2+hr).
The sign of √6 is immaterial since (2+√6)(2−√6)=−2 is a square on these primes. Thus a nonsquare 2+√6 means exactly **one** reciprocal pair survives. If it is square, both pairs survive or both fail, and either individual character separates the cases.

Concrete values (one root of each reciprocal pair, with its largest power depth j such that z is a 2^j-th power) are:

| ℓ | branch representatives z | depths j |
|---:|---|---|
| 97 | 48, 9 | 1, 2 |
| 409 | 319, 69 | 1, 3 |
| 937 | 456, 98 | 1, 1 |
| 2089 | 1161, 289 | 2, 2 |
| 3361 | 882, 14 | 3, 3 |

Each row can be checked by substituting into R and testing z^((ℓ−1)/2^j)=1, then testing the next available depth. At 2089 both pairs survive the first proper-extension test; at 3361 both survive the second.

## A product observer at every depth

Take any representatives z+,z− of the two reciprocal pairs. The products across the pairs, including the two possible inversions, are exactly the four roots of
    T(V)=V⁴+12V³+166V²+12V+1.
Indeed the two trace values of these products are
    (t₊t₋ ± √((t+²−4)(t−²−4)))/2 = −6 ± 8√(−2);
here t₊t₋ denotes the product of the two branch traces. This proves the polynomial identity by the reciprocal trace substitution. In particular both original pairs can survive at depth j only if every root of T survives there. If one pair is already known to survive, survival of any one product is equivalent to survival of the other pair.

More precisely, if both pairs have reached depth j−1, at the next step their survival bits agree exactly when all products survive, and disagree exactly when none survive. This is the multiplication law in the order-two quotient of the two successive power subgroups (take j≤v₂(ℓ−1)). Thus the auxiliary quartic reads precisely the disagreement at each joint step without assigning names to the two phases. It does not decide which phase is realized by a global Gaussian input.
