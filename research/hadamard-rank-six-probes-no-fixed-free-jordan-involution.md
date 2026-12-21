# A passing rank-six seven-probe corner has no linear autotopism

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

## The other even cases, and the full symmetry exclusion

Write N for the involution minus identity on each chart. The three ranks coincide by the same kernel-permutation argument. Let their common rank be r. Pick a nonzero parameter v=N_V a. For every fixed input u, bilinear equivariance gives
```
B(v,u)=N_W B(a,u).
```
Consequently B(v) on fixed input has rank at most r. But v is fixed, its unique null line is fixed, and the fixed input has dimension 6−r, so the restriction has rank 5−r. Thus 5−r≤r, eliminating r=1 and 2. The only remaining involution, r=3, was excluded by the census above.

Finally, the action of the autotopism group on parameters is faithful: fixing the parameter space pointwise fixes every right and left kernel vector by equivariance, hence fixes the other two charts. Its order therefore divides |GL₆(2)|. The [odd-order prime filters](heraclitus-rank-six-seven-probe-odd-autotopism-prime-filters.md), using the [mixed order-seven census](weil-tower-rank-six-probes-no-mixed-seven-autotopism.md), exclude elements of all possible odd prime orders 3,5,7,31. The involution argument above excludes order two. Cauchy's theorem now makes the entire linear autotopism group trivial.

Thus any seven-probe rank-six witness must be completely asymmetric in the precise sense of linear autotopisms of its complementary tensor. This is not a proof of nonexistence and does not address possible symmetries that permute the three tensor legs.
