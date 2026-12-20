# Leaving the shortest plane costs one more cell when only two axes are shortest

The [initial rainbow-box Ferrers hierarchy](https://github.com/eliottcassidy2000/math/blob/6c2613dd4265fa5d8d57fcb882e6800b599f50ca/research/nemenyi-bsd-rainbow-box-first-two-s-compressed-erasure-thresholds.md) ends at s² erasures for 2s−1 independent marks. With at least three axes of length s, the [next sharp cost](https://github.com/eliottcassidy2000/math/blob/c7bcb07e4fdef660de89999c460e119721cbc527/research/hadamard-bsd-rainbow-box-first-mark-beyond-a-plane.md) is s²+s−1. **With exactly two shortest axes of length s and at least one longer axis, the next cost is instead s²+s.** The statement is uniform over fields and for a threshold of |A|^(2s) compatible completions over any nontrivial finite abelian coefficient group A.

## Lower bound

Compress to a downset and choose 2s distinct outer marks, together with one full axis line ending at each mark. They are distinct lines. Charge intersections with a star as in the earlier triangle-free argument.

* If at least one chosen line is long, the sum of line lengths is at least 2s²+1. When the charged graph has at most s²−s+1 edges, the union therefore costs at least s²+s. When it has more edges, the dense-case argument of the previous theorem applies unchanged: its lines form two parallel families in a single plane. If one family is long, their lengths and the sizes s−u and s+u of the families give union size at least s²+u²+(s−u)≥s²+s.
* If every chosen line is shortest, the two possible directions split the graph into separate parallel shortest planes; different planes have no intersection. In one such plane with b chosen lines there are at most floor(b²/4) intersections, and b≤2s−1: the full s×s plane has only 2s−1 distinct outer marks in its two directions. Write b_i for the occupancies, summing to 2s. The function f(b)=floor(b²/4) has nondecreasing integer increments. Moving one line from a smaller nonempty group to a larger group below the cap cannot decrease ∑ f(b_i); thus the total is at most f(2s−1)+f(1)=s²−s. Again the union costs at least s²+s.

## Attainment and interpretation

Erase the full shortest plane with all longer coordinates zero, then erase one full shortest-direction line in the immediately next layer of a longer coordinate (value 1). Choose its other coordinates zero. This remains a downset, has s²+s cells, and gives one new outer mark, for 2s in all. No full longer line is needed. In a 3×3×4 box, the sixth threshold is therefore **12**, whereas in 3×3×3 it is **11**. If the box has only the two shortest dimensions, q=2s exceeds its entire ambiguity dimension and is impossible.

The exact distinction is between vertical reuse of a coincident cell and copying a minimal line into a new layer. It is a finite case of the [named Ferrers carry register](https://github.com/eliottcassidy2000/math/blob/ac2ffd6335c266d82cdcc047c9b797612531791f/05-knowledge/results/duck_zeckendorf_20260925.md), not an arithmetic comparison in the BSD manuscript.
