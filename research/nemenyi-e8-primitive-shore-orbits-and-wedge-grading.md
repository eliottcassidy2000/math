# Primitive quartic shore axes in E8: 17,280 and 604,800

The [marked A7 subsystem](nemenyi-quartic-e8-a7-shore-root-grading.md) of the quartic magic pencil admits a precise gluing and orbit dictionary. Its primitive norm-eight axis W is the missing dimension from the K4,4 cell bank.

## Exterior-power grading

In the eight marked exceptional-section coordinates v=(v_i) with Gram I+J, put S=Σv_i and h=⟨v,W⟩. The orthogonal projection to the standard sum-zero A7 hyperplane has coordinates
z_i=−v_i+h/8+S/2 on the four row labels,
z_j= v_j+h/8−S/2 on the four column labels.
Indeed their sum is zero and z_i−z_j=S−v_i−v_j is the pairing with cross-cell line section L_ij. Since those roots generate the orthogonal complement, this defines the isometric projection. The residual component along W is (h/8)W.

All projection coordinates are congruent mod1. For example the root v=e_1 has h=1, S=1, and z coordinates all congruent to −3/8. The class in A7*/A7≅Z/8 is therefore 3 at h=1, and additive for all heights (the height-zero kernel is exactly A7). In general k≡3h mod8; a representative of class k has coordinates congruent to −k/8. Its shortest vectors are the k-subset weights with k entries 1−k/8 and 8−k entries −k/8: minimizing the sum of squares with fixed congruence and zero sum forces coordinate differences at most one. Their squared norm is k(8−k)/8.

For roots with h=±1,±2,±3 this minimum is exactly 2−h²/8, so the roots correspond bijectively to the weight sets of exterior powers Λ^k of the standard eight-dimensional representation, k=3h mod8. This explains the 56,28,8 layers structurally and reconstructs each named root from its subset. The zero layer is the 56 roots of A7 itself.

## Exact orbit computation

Work with scaled integer coordinates n=3v; all eight coordinates have one common residue mod3, and n²+(Σn)²=9⟨v,v⟩. A DP indexed by (Σn_i²,Σn_i) counts 17,520 norm-eight vectors: 5,742 in residue zero, 5,889 in each other residue. A nonprimitive norm-eight vector is twice a root because E8 is even and has minimum norm two; there are 240. Hence 17,280 primitive norm-eight axes with sign retained.

An exact reflection BFS, starting at W=(3,3,3,3,-3,-3,-3,-3) in scaled coordinates, gives all 17,280 as a single orbit. The following independent replay uses no lattice library.
```python
from itertools import product
from collections import Counter
roots=[]
for c in range(3):
    for a in product([x for x in range(-4,5) if x%3==c],repeat=8):
        s=sum(a)
        if sum(x*x for x in a)+s*s==18:
            roots.append((a,s))
assert len(roots)==240
counts=[]
for c in range(3):
    T=Counter({(0,0):1})
    for _ in range(8):
        U=Counter()
        for (q,s),n in T.items():
            for x in range(-8,9):
                if x%3==c and q+x*x<=72:
                    U[q+x*x,s+x]+=n
        T=U
    counts.append(sum(n for (q,s),n in T.items() if q+s*s==72))
assert counts==[5742,5889,5889]
w=(3,3,3,3,-3,-3,-3,-3)
seen={w}; queue=[w]
for a in queue:
    s=sum(a)
    for r,t in roots:
        ip=sum(x*y for x,y in zip(a,r))+s*t
        assert ip%9==0
        k=ip//9
        b=tuple(x-k*y for x,y in zip(a,r))
        if b not in seen: seen.add(b);queue.append(b)
assert len(seen)==17280==sum(counts)-240
```

For any fixed W, its stabilizer acts on A7 by permutations of eight coordinates: the A7 reflections supply S8, and an extra negative sign would reverse the discriminant class k despite preserving h, violating k=3h at h=1. The 70 oriented complete K4,4 banks are the directed root sets from an arbitrary four-subset to its complement. Each bank determines its A7 span and hence the unoriented axis {W,−W}. Consequently the total number of such marked root banks in E8 is 17,280×70/2=604,800; they form one Weyl orbit. The bank stabilizer is (S4×S4)⋊C2 of order 1,152: shore permutations preserve W, while a swapped shore together with global negation preserves the directed bank but reverses W.

This extends only the embedded lattice and marked root banks of the quartic carrier, not arbitrary prime arrangements. Archive roots: [604800 corner-slice constant P8](https://github.com/eliottcassidy2000/math/commit/310a26d1be7e3458bfe19f40b770161664b0baef), [measurement split atom ±1](https://github.com/eliottcassidy2000/math/commit/f30be78f0bac6c40e053993be3e044d8328cb0e3), [hypercube spectral projection principle](https://github.com/eliottcassidy2000/math/commit/2c2e4917d0f26d05404960fe766560bafb23385f). The 17,280=10×1728 echo is numerical; the exterior-power and primitive-axis gluing statements are exact.
