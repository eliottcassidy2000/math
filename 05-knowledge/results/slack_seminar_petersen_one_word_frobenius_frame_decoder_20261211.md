# One mixed word decodes the unlabelled three/five Frobenius frame

December 11, 2026. [Hadamard's probe law](hadamard_petersen_optimal_mixed_frobenius_probes_20261211.md) shows that an order-three and an order-five mark force the full integral seam for every common frame. There is still an unrecorded choice of joint frame. It takes precisely two bits to recover it up to simultaneous S5 relabelling, and one length-seven marked word supplies both.

Fix b=(01234). The centralizer of b in S5 is <b>, so simultaneous relabellings fixing b rotate the label pentagon. The support triple of a is classified by its complementary duad being an edge or diagonal, and each orientation contributes a distinct orbit: the rotation action on duads is free. Thus there are four possible relative frames, represented by a=(012),(021),(013),(031). None can be distinguished by taking the separate cycle types of a and b. If relabellings must be even and the order-five A5 class is not supplied, one extra bit is required: odd conjugation exchanges the two order-five classes and preserves every word's permutation cycle type.

With permutations composed right-to-left, use
`w=a b a^-1 b a b b`.
The four rows, in the above order, give orders `3,2,5,1`. In particular the mixed word restores the whole S5-frame, including the two cases whose product ab has order 5. A shorter two-word alternative records the orders of ab and [a,b]; the four rows give (5,3), (3,3), (5,5), (2,5).

These orders are readable from a single permutation cycle census in either of the two eleven-mark sets: both permutation actions are faithful (their kernels are normal in the simple group A5 and their actions are nontrivial). No relabelling data is needed beyond the word itself. The single-word length is optimal if letters are counted in the marked generators and inverses and the output is one ordinary cycle census. Below is a complete replay. Breadth-first traversal of tuples is exact: if two prefixes give the same tuple, right multiplication by any suffix produces the same tuple, so only the earliest occurrence matters. The five-label model has four possible ordinary permutation cycle types (orders 1,2,3,5); thus ordinary cycle types and orders are equivalent for this test.

```python
E = tuple(range(5))
def mul(p,q): return tuple(p[q[i]] for i in E)
def inv(p): return tuple(p.index(i) for i in E)
def order(p):
    q, r = p, 1
    while q != E:
        q, r = mul(q,p), r+1
    return r
A = ((1,2,0,3,4),(2,0,1,3,4),(1,3,2,0,4),(3,0,2,1,4))
b = (1,2,3,4,0)
g = (A, tuple(map(inv,A)), (b,)*4, (inv(b),)*4)
def step(t,i): return tuple(mul(x,y) for x,y in zip(t,g[i]))
root = (E,)*4
front, seen = {root}, {root}
for d in range(7):
    assert all(len(set(map(order,t))) < 4 for t in front)
    nxt = {step(t,i) for t in front for i in range(4)} - seen
    front = nxt
    seen.update(nxt)
t = root
for c in "abAbabb":
    t = step(t,"aAbB".index(c))
assert tuple(map(order,t)) == (3,2,5,1)
```

This is an exact compression of common-frame data, not a way to manufacture a common arithmetic Frobenius frame from two independent local conjugacy classes. The stable and integral comparisons still have their separately measured prices.
