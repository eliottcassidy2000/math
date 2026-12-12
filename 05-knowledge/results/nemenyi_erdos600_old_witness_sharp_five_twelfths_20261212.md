# Erdős #600: sharp 5/12 augmentation with old witnesses in progression hosts

This extends the [one-join 1/3 repair](https://github.com/eliottcassidy2000/each-problem/blob/f1468301083cf4bf7952cb45d7238248b8046629/erdos-600/three-direction-cyclic-repair.md). It is a same-order insertion theorem for explicit hosts, not a solution of [Erdős #600](https://www.erdosproblems.com/600). It differs from [the translated-middle doubling](https://github.com/eliottcassidy2000/math/blob/19a6b8c1433b5b15a650de86a7be565803e0660b/05-knowledge/results/erdos600_book_cap_matched_outer_lift.md), which need not give every addition a witness consisting of two old edges.

## Sharp upper bound even for nonuniform choices

Let the parts X,Y,Z be copies of an odd-order cyclic group of size M. For each step in a progression-free A, put in all the triangles with vertices (X_i,Y_(i+a),Z_(i+2a)). In the starting graph every edge belongs to exactly one triangle: the displacement equation is a+b=2c with a,b,c in A and therefore all are equal. Each of the three joins has R=M|A| old edges.

Allow any additions between parts, not necessarily full displacement banks. Impose page cap two, and require each new edge to have an **old witness**: it must lie in a triangle with two old edges. Let x,y,z count new edges in XY,YZ,XZ, respectively.

A new XY edge uses at least one old XZ and one old YZ edge. A new YZ edge uses at least one old XZ and one old XY edge. An old witness to a new XZ edge of displacement d is an ordered pair (a,b) from A with a+b=d. Since a=b would make the XZ edge old, swapping the steps gives a second distinct middle vertex, thus two old XY and two old YZ edges. Each old edge has capacity for at most one extra triangle and every triangle counted here has exactly one new edge. Hence
```
x+y <= R
x+2z <= R
y+2z <= R.
```
Adding half of the first inequality and one quarter of each of the other two yields x+y+z <= 5R/4. The fraction among the 3R old edges is at most 5/12. Equality requires x=y=R/2, z=R/4 and saturation of every old edge. No triangle containing exactly two new edges can then occur. More generally an augmentation of size r, not necessarily all old-witnessed, has at least r-5R/4 additions without old witnesses: remove those additions to apply the bound. A doubling must therefore obtain at least 7/12 of its added edges without old witnesses.

## Four-step equality gadget

Take low steps A0={0,1,10,11}. Retain the old banks, and insert:
```
XY: -1,22
YZ: 2,19
XZ: 21
```
For a triangle, let (u,v,w) be the displacements in XY,YZ,XZ, so u+v=w. The four old triangles in displacement space are (a,a,2a). The full list of additional displacement triples is
```
(-1,1,0)   (22,0,22)
(0,2,2)    (1,19,20)
(10,11,21) (11,10,21).
```
This is verified by checking the 6×6 sums of the two adjacent banks against the outer bank {0,2,20,22,21}. Every old displacement in each join occurs once in the new triples. Each new displacement occurs once, except the new XZ shift 21, which occurs twice. For each edge and matching displacement triple there is exactly one third vertex. Thus the resulting graph has cap two, and every new edge has an old witness. No triangle uses two or three new edges.

## Dense amplification without mixed high digits

For any ordinary progression-free B contained in [0,L], take A={100h+a : h in B, a in A0}. In the XY and YZ joins place copies of the respective banks at high displacement 100h; in XZ place the outer bank at 200h. Use any odd modulus M>200L+100. In all three joins the translated banks have distinct representatives modulo M. In the triangle equation, 100(h1+h2-2h3) is the difference of low displacements modulo M. The absolute difference of the full expressions is at most 200L+63, so no wrap is possible, and the low difference has magnitude below 100. Thus the high indices agree by progression-freeness of B, and only the local list above survives. The same argument with just the old banks shows that A is progression-free in the cyclic group.

There are 12M|B| old edges and 5M|B| additions. Choosing a Behrend-sized B and M of order L makes both edge counts n² exp(-O(sqrt(log n))) at n=3M, in the usual lower-bound sense. The construction does not imply that any unrestricted extremizer contains this configuration or admits a comparable repair.

## Exact replay

```python
from collections import Counter
A = [0, 1, 10, 11]
old = [A, A, [2*a for a in A]]
new = [[-1,22], [2,19], [21]]
J = [old[i]+new[i] for i in range(3)]
T = [(u,v,u+v) for u in J[0] for v in J[1] if u+v in J[2]]
assert len(T) == 10
for t in T:
    assert sum(t[i] in new[i] for i in range(3)) <= 1
for i in range(3):
    C = Counter(t[i] for t in T)
    assert set(C) == set(J[i])
    assert all(C[t] == 2 for t in old[i])
    assert all(C[t] == (2 if i==2 else 1) for t in new[i])
```

The reusable idea is to charge an insertion by its **full old-witness multiplicity**, not just by one chosen certificate. Swapping the two progression steps is invisible if one retains only the outer displacement, but it doubles the capacity charge. The sharp example makes that loss of order exact.