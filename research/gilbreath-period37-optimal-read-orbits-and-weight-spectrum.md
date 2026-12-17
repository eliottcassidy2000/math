# The 37-clock: disjoint hyperplanes, optimal read orbits, and code weights

The [projection census](https://github.com/eliottcassidy2000/math/blob/88f58d7b36bcab9b7bd8b1ae9cc949b3cc5fcba6/research/gilbreath-prime-37-projection-orbits-and-trace.md) and [projective stabilizer](https://github.com/eliottcassidy2000/math/blob/2cdd5c12c4a3ae197c72744e195b34c15edc4879/research/gilbreath-period37-projective-system-exact-automorphism-group.md) give an exact classification of **subfield-linear** optimal nine-bit kernels. Write J=F_512, K=F_(512²), F=F_(512⁴), and S=H/J* for the 6,327 occupied projective points of the fold subgroup H. Optimal binary kernels are known to have codimension nine. The results here classify those that are J-linear, not arbitrary binary kernels.

## The two symmetry types of optimal reads

A J-hyperplane in F is the inverse image of a J-line in K under a K-linear projection F→K. Its unique K-line fixes the normalized projection up to nonzero output scaling. For a clean projection, the J-line must belong to the empty cubic class. Each cubic class in K contains 171 J-lines because J* is contained in the cubic subgroup. Since there are 148 clean projections, each with one empty class, there are exactly **25,308** disjoint hyperplanes.

Multiplication by H/J* acts freely on all J-hyperplanes: by trace duality the hyperplane labeled by [β] is sent to [β/v] by v. The projection of each orbit to the K-line has size 37 and its fiber has size 171. Thus its four free orbits correspond exactly to the four clean slope orbits. The binary Frobenius pairs them into **two semilinear orbits of 12,654 kernels** each, with stabilizers of order 18. If the output is given a named binary basis, multiply the kernel count by |GL(9,2)|; up to arbitrary invertible output recoding there are just the 25,308 kernels.

## The full hyperplane weight enumerator

For one normalized projection, write n0 for the number of occupied directions erased, and n1,n2,n3 for the counts in the three nonzero cubic classes. A hyperplane formed using a J-line of class j contains exactly 171 n0 + nj points of S. The first term is the entire marked part of an erased K-line. Each non-erased occupied line meeting class j contributes exactly one point, since its scalar coset meets the selected J-line in one projective point. Each j occurs for 171 choices of the J-line.

Using the exact replay in the projection census **before** filtering for missing colors gives the following distribution. The left column is intersection size; a corresponding codeword has weight 6,327 minus that size. Multiply the right column by 511 to count nonzero codewords rather than projective classes.

```text
0 25308
5 227772
6 1366632
7 2505492
8 7744248
9 7136856
10 19056924
11 12527460
12 26193780
13 11844144
14 20043936
15 7288704
16 9034956
17 3188808
18 3214116
19 936396
20 1138860
21 455544
22 455544
25 75924
171 12654
207 6327
```

To reproduce this table, append the following to the projection tally in the linked replay:
```python
weights = Counter()
for c in range(q+1):
    for j in (1,2,3):
        weights[171*tab[0][c]+tab[j][c]] += 171
assert sum(weights.values()) == (512**4-1)//511
assert weights[0] == 25308 and weights[207] == 6327
assert sum(t*n for t,n in weights.items()) == 6327*(512**3-1)//511
assert sum(t*(t-1)*n for t,n in weights.items()) == 6327*6326*513
```

The generalized Hamming weights of this four-dimensional J-code are **(6120, 6156, 6326, 6327)**. The first comes from the 207-point hyperplanes. For the second, a projective line is either in the K-spread, when it contains 171 or zero points, or it meets each of the 37 occupied spread lines in at most one point. The third is attained by choosing a marked point, and the fourth has empty common zero set. These are exact properties of the auxiliary code; they impose no unproved bound on prime-gap heights.
