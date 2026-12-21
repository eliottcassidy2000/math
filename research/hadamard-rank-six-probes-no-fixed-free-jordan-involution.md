# Rank-six seven-probe corner: no involution with three two-blocks

Extend the [odd-order autotopism filters](heraclitus-rank-six-seven-probe-odd-autotopism-prime-filters.md) to the largest possible unipotent involution. A passing complementary corner cannot have an autotopism whose parameter involution has binary Jordan shape (2,2,2).

Let the involution act on parameter V, input U and output W. The two kernel permutations from the [border criterion](lagrange-tower-seven-probes-corank-one-pencil-and-border-test.md) are equivariant (use the inverse dual output action for the left null). Hence the three fixed spaces each have dimension three. For any nonzero fixed v, the right kernel line is fixed, so restricting B(v) to the fixed input gives rank two into the fixed output. The right kernel vectors on this restricted 3×3 pencil are still all distinct, and the actual right border restricts to a linear right border equal to 1 on every nonzero parameter's null vector. The following tiny binary census proves that this is impossible, even without requiring the left border on the fixed spaces.

Normalize one nonzero slice to diag(1,1,0) by separate input and output changes. Encode a matrix by its three consecutive three-bit columns in a nine-bit integer. Among the triples with that first matrix, exactly 960 ordered pairs of next slices make all seven nonzero slices rank two with distinct right kernels. None admits a linear right border.

```python
def apply(A, x):
    r = 0
    for j in range(3):
        if x >> j & 1:
            r ^= (A >> (3*j)) & 7
    return r

def kernel(A):
    return [x for x in range(1,8) if apply(A,x) == 0]

null = [kernel(A) for A in range(512)]
A = 17  # columns 1,2,0
count = good = 0
for B in range(512):
    if len(null[B]) != 1 or len(null[A^B]) != 1:
        continue
    for C in range(512):
        mats = (A,B,A^B,C,A^C,B^C,A^B^C)
        if any(len(null[M]) != 1 for M in mats):
            continue
        k = [null[M][0] for M in mats]
        if len(set(k)) != 7:
            continue
        count += 1
        good += any(all((apply(D,v) & x).bit_count() % 2
                        for v,x in enumerate(k,1)) for D in range(512))
assert (count,good) == (960,0)
```

This excludes the rank-three involution of the six-dimensional parameter space. It does not exclude the other two involution shapes, or an asymmetric corner.
