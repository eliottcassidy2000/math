# A 1,805-tie conditional Moore certificate at depth six

The farther endpoint of a hypothetical degree-57 Moore graph admits **at most 1805 positive ties at dyadic depth six**, improving the [seven-branch bound](./gauss-moore-seven-branch-depth-six.md) and later eight-branch repairs. The optimal unrestricted count 1730 is not reached. The change is to prune from **56 branches**, using redundant spectral pins instead of requiring the induced leaf set to have low degree.

## 1. Count the missing modes by four moments

Root the breadth-first tree at o, leave one branch entirely untouched, and put all 3136 leaves in the other 56 branches in H. Interbranch edges are perfect matchings, so the induced adjacency M is a 55-regular cover of K56. Write P for the ambient −8 projector, K=15P=7I−A+J/65. The constant eigenvalue of K[H] is 7−55+3136/65=16/65>0. Its kernel consists exactly of the eigenvalue-7 modes of M. Each such mode extended by zero is in E_+: the compressions annihilate it in the PSD quadratic form, so P kills its full lift, and it has sum zero since 7≠55.

By girth five, the first five traces of M are n,0,nd,0,nd(2d−1), where n=3136 and d=55. Remove the quotient eigenvalues 55 once and −1 with multiplicity 55. The residual moment vector, degrees zero through four, is

    (3080, 0, 169400, -166320, 9649640).

For q(x)=x²+9x+8, the residual sum of q(lambda)² is 23284800. Each copy of seven contributes q(7)²=14400. Therefore m=dim ker K[H] is at most 1616.

## 2. A basis and a small redundancy bank

Choose m coordinates in H that identify a kernel vector, and take the dual basis of kernel vectors, one per coordinate. A nonzero real +7 eigenvector has at least 50 positive and 50 negative coordinates. To see this, write x for its positive weights on a positive support S. The induced adjacency M_S satisfies M_S x≥7x and hence M_S² x≥49x. The row sums of M_S² are at most |S|−1 by girth five. Applying this at a maximum coordinate gives |S|≥50. The same applies to the negative support. This is the real-support version of the [mass-50 bound](./lagrange-moore-positive-relation-mass-fifty-midpoint-obstruction.md).

Consequently each dual vector is nonzero on at least 99 coordinates outside the identifying basis, since exactly one basis coordinate is nonzero. Add extra pins greedily, covering as many previously uncovered dual vectors as possible. After a extra pins, if u dual vectors remain uncovered, one new pin covers at least ceil(99u/(3136−m−a)) of them. For m≤1616 this greedy budget is at most 76. To see the worst-case bound, note that for m smaller the same process can be bounded with starting value 1616 and denominator 1520−a by including 1616−m unused coordinates as already-pinned placeholders: instead, start with *1616 pins*, including the m basis pins and arbitrary extra coordinates. Any dual already detected at one of those extra coordinates requires no further hit, and any still uncovered retains all of its ≥99 nonzero nonbasis coordinates among the free positions. Now the stated ratios apply verbatim. The arithmetic certifies the budget:
     
```python
u = 1616
for a in range(76):
    den = 1520-a
    u -= (99*u + den-1)//den
assert u == 0
```

After adding these pins, *dropping any one pin* still identifies the kernel: deleting a nonbasis pin keeps the basis; deleting a basis pin leaves its dual vector detected at another coordinate. Delete from the tree every unpinned leaf in H. Thus at most 1692 of its leaves remain, and both the deleted principal block and its extension by any one pinned leaf are positive definite.

## 3. Every retained cut carries flow

The cut and weighted-tie argument is as in [the eight-branch proof](./hadamard-moore-eight-branch-weighted-depth-six.md). Since deleted columns are independent under P, the retained tree spans the entire +7 relation space. For any cut we must show that its projection is outside the deleted-column span. A vector f in ker P would have (7I−A)f constant across all vertices.

* For a pinned leaf, use the positive definite extension just proved.
* For a leaf in the untouched branch, a lift f=e_v modulo deleted coordinates gives a zero entry at the root in (7I−A)f and a −1 entry at its parent, impossible.
* For a center b the cut projection is −7p_b−p_o, modulo the deleted columns. A lift f=−7e_b−e_o modulo deleted coordinates gives a zero entry at the root. At the untouched center its entry is 1 if b is a different center; if b is that center, the entry is −48. In either case it cannot be constant.

So one may take a rational flow from the −8 eigenspace vanishing on the deleted coordinates with every retained cut nonzero. Its divergence is killed by A+8I, so the positive weighted combination of signed mass-63 edge relations vanishes. Each relation has one padding share at denominator 64, giving the common displacement certificate without a midpoint. There are at most 3249−3136+1692=1805 retained edges, proving the bound.

All statements are conditional on existence of the ambient graph. The explicit test is an eigenvalue-multiplicity estimate plus an erasure-tolerant pin bank, not a small-degree spectral-radius criterion.
