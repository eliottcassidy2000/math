# Pascal face errors and an exact half-period boundary tradeoff

The [single-flip mixed-boundary obstruction](https://github.com/eliottcassidy2000/math/blob/ae808ea03e36f8e5982c02d1edd022d157fd24f5/research/gilbreath-arbitrary-boundary-traces-and-exact-carry-masking.md) uses a tensor rectangle when the packet width is divisible by the dyadic duration. Here the same argument applies to a whole face of flipped addresses. At a width shifted by **half a duration**, the highest binary digit becomes a genuine two-channel split, which can make mixed masks feasible at budgets that permit neither pure mask. As the [two-boundary and integer-carry card](https://github.com/eliottcassidy2000/abstract-structures/blob/1a1b51a52ad370574e8705386062e029b10d3af0/abstract-concepts/gilbreath-two-boundary-trace-pascal-and-integral-carry.md) stresses, these are exact statements about the binary map, not lifts of prime-gap carries.

Let T=2^k, k≥1, L≥T. Work over F₂ modulo v^T. With incoming edit polynomial C and terminal edit polynomial Y, the telescoped equation for suffix edit E is
```
z E(z) = C(v) + (1+v)^(-L) J(Y)(v),
J(v^s)=v^s/(1+v)^(s+1),  z=(1+v)^(-1).
```
This follows by multiplying the two-trace identity by z and using u=vz. A flipped suffix bit of index j contributes (1+v)^a for a≡−j−1 mod T. If several edits have the same residue, cancel them first. Assume the remaining complemented residues form one face of the k-bit cube, i.e. some digits fixed at zero, some fixed at one, the others free.

## Width divisible by T

Let A=2^(number of fixed ones), B=2^(number of fixed zeros). A pair of budgets (c,y) is feasible iff c≥A or y≥B.

Use the tensor decomposition by binary digits, with each digit having the monomial basis (e₀,e₁) and the J basis (e₀+e₁,e₁). The sum of all face atoms factors: a fixed-zero digit has vector e₀, a fixed-one digit e₀+e₁, and a free digit e₁. Use monomial coordinates on the fixed-one digits and J coordinates on fixed-zero digits. Contract every free digit with the functional taking e₀ to 0 and e₁ to 1. The target is now an all-ones A-by-B rectangle; an incoming edit is confined to one row and a terminal edit to one column. Hence an untouched row and untouched column contradict any mask, giving the necessary disjunction. In the original full tensor the target has weight A in the monomial basis and B in the J basis, giving the two matching pure masks. Thus flipping every address of a face can cost less than masking even a single interior address; additivity in the number of flips fails.

## Width L ≡ T/2 mod T

Let A and B now count only the fixed ones and fixed zeros in the **lower k−1 digits**, as powers of two. Let q=2 if the highest digit is fixed at one, and q=1 otherwise. Then feasibility is exactly
```
floor(c/A) + floor(y/B) >= q.
```

Indeed (1+v)^(-L)=1+v^(T/2). Its multiplication on the highest digit sends e₀ to e₀+e₁ and fixes e₁, with no interaction with lower digits. It therefore cancels precisely the highest-digit J basis change. The edit map splits into two independent raw half-banks, both with the original lower-digit J action. The target highest factor e₀ or e₁ occupies one half, while e₀+e₁ occupies both. Apply the preceding rectangle criterion independently in every occupied half. Allocating a pure mask to each half attains exactly the displayed tradeoff; no sharing of edits between halves is possible.

For example take T=64, L≡32 mod 64, and a two-address face with the highest digit fixed at one, two lower digits fixed at one, two fixed at zero, and one free. The minimal budget pairs are (8,0), (4,4), (0,8). The middle pair is legal even though neither of its individual budgets can mask the face on its own. With arbitrary widths, the same algebra separates the lower bits below the lowest set bit of L mod T, but the upper factor need not cancel J; no all-width mask formula is asserted.

Exhaustive check: T=2,4,8,16; every cube face, both width residues, every possible terminal edit, and the induced minimal terminal cost for each incoming budget. The formula matched all 3,348 face/width/budget cells. For replay form each J column by setting the bits whose times contain its index as a binary submask. At the half-width residue XOR each column with its shift by T/2, truncated at T. Enumerate terminal edit vectors and compute the uniquely determined incoming vector by XOR with the summed face target. No edit is presumed realizable by consecutive prime gaps.
