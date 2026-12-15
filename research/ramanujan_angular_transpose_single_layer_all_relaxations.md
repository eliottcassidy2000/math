# Every relaxed digit on one transpose angular layer

Use the **transpose** (input-column-weighted) angular image for B=(Z/p^b)^2, odd p, weight 1≤j≤p−2. Put k=p−1−j. Confine an ambiguity to order-p^d marks, allow the output there to vary by p^(2b−d−h) y, and call y primitive if some entry is nonzero mod p. Count all changing marks. The precise nonzero-leading-digit threshold is

    minimum support = p^(h−1)(k+2),   1≤h≤d.
    No primitive word for h>d.

The statement about no primitive word refers to the normalized reciprocal kernel; when a proposed allowance is fractional, it does not create a new integral ambiguity. More precisely, the leading-digit code at (d,h) is the first-relaxed code at depth d−h+1, pulled back by reduction to that depth. It is not just a cardinality equality. This extends the [depth-two second-relaxed deep case](https://github.com/eliottcassidy2000/absolute-shtuka/blob/a4b51824c207b107a38367b64246f1b4dfca2e75/notes/scalar-angular-depth-two-second-relaxed-all-prime-erasure.md) to all b,d,h, with exact support permitted on a single layer. It is a different convention from the [row-weighted single-layer theorem](https://github.com/eliottcassidy2000/math/blob/7df603743206af71bec1ec2ec82e72cf59afda2b/research/scalar-angular-balanced-single-layer-multidigit-erasure.md).

## The normalized read

Use the reciprocal inverse and remove the depth-d column factor. At row depth r the result requires the level-t kernel F_t applied to y to vanish modulo p^h, where t=r+d−b. On the fixed layer this means all levels 1≤t≤d, each acting on the sums of y over fibers to level t; rows with t≤0 read zero. F_1 is the elementary angular matrix, and each F_t for t≥2 acts on disjoint sibling fibers as the cyclic convolution with the Teichmüller lift of x^k (times a chart unit). See the [marked inverse calculation](https://github.com/eliottcassidy2000/math/blob/967c6df2f6a3c882d4978c7ed8b08df74a0cce87/research/ramanujan_angular_balanced_first_relaxed_erasure_distance.md).

## One digit of relaxation costs one whole sibling replication

For d≥2 and h≥2, let Y(T) be the polynomial of a deepest sibling vector of length p and let ζ be a primitive p-th root of unity, π=ζ−1. The convolution multiplier at ζ has π-valuation p−1−k: in the expansion using binomial moments, the lowest degree not divisible by p is p−1−k. Hence Y(ζ) is divisible by π^((h−1)(p−1)+k). Since the evaluation map Z_p^p→Z_p[ζ] is onto with kernel the constant vector, write y=z·1+p^(h−1)w in this sibling fiber. The correction satisfies w(ζ)≡0 mod π^k, so its coefficient sum is divisible by p (k≥1). The sibling sum is therefore divisible by p and

    sum(y)/p ≡ z mod p^(h−1).

Consequently the primitive digit is constant on the siblings, and the parent word s=sum(y)/p satisfies precisely the (d−1,h−1) conditions from all the lower row banks. Conversely any parent solution s lifts by assigning the constant sibling vector s_P·1 over each parent P. Its top convolution is zero exactly, and its lower row responses are p times the parent responses. This proves the equality of leading codes by recursion. A primitive digit occupying one parent forces all p children to move; the constant lift attains that support cost without any spill.

At h=1, the exact minimum is k+2 by the [Vandermonde proof](https://github.com/eliottcassidy2000/math/blob/967c6df2f6a3c882d4978c7ed8b08df74a0cce87/research/ramanujan_angular_balanced_first_relaxed_erasure_distance.md). At d=1 and h≥2, the reciprocal elementary matrix composed with the original is p times a unit, so a kernel vector mod p^h is necessarily divisible by p. This gives the claimed formula and cutoff.

For example at p=3, b=d=4, relaxing by one, two, three and four digits needs respectively 3,9,27,81 moves. The 81-mark case copies an elementary three-point dependence onto three entire level-one fibers. This is an integral scalar model, not a projective Lean comparison.
