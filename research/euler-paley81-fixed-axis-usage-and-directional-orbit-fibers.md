# The 42 and 44 ternary Hamilton classes split into 36+6 and 24+20

Refine the [86-orbit classification](paley81-nontranslation-hamiltonian-orbits-and-prime-normalizer-law.md) and [marked deck census](euler-paley81-order-nine-deck-hamilton-cycle-census.md). Retain the integer number z of fixed-axis edges in the marked nine-vertex quotient cycle for the order-nine symmetry on the four-axis ternary cube. The full return table is

```
z \ return      0    1    2    3    4    5    6    7    8
0              18    0    0    0    0    0   54    0    0
1               0    0   72    0    0   72    0    0   72
2               0  108    0    0  108    0    0  108    0
3              90    0    0  108    0    0  108    0    0
4               0    0   60    0    0   60    0    0   60
5               0   18    0    0   18    0    0   18    0
6               0    0    0    6    0    0    0    0    0
```

Only z=1,2,4,5 yields Hamilton lifts. The full 81-edge directional inventories are respectively (24,24,24,9), (21,21,21,18), (15,15,15,36), (12,12,12,45), with the fixed direction listed last. The fixed coordinate occurs 9z times in the nine concatenated lifts. The other coordinates are equidistributed because the deck group permutes them transitively. This named fixed-axis count is invariant under conjugation of the deck group: the fixed axis of its nontrivial permutation subgroup remains distinguished. The residual normalizer acts freely with order nine, so the exact orbit counts at z=1,2,4,5 are **24,36,20,6**, respectively. This resolves the return-one count as 36+6 and the return-two count as 24+20.

For a replay, use the nine-address verifier from the linked census, appending the edge label j to each entry in R. Then replace the final traversal by:
```python
D=Counter()
def dfs(q,seen,h,z):
    for v,k,j in R[q]:
        zz=z+(j==3)
        if len(seen)==9:
            if v==(0,0): D[zz,(h+k)%9]+=1
        elif v not in seen:
            dfs(v,seen|{v},(h+k)%9,zz)
dfs((0,0),{(0,0)},0,0)
assert [sum(D[z,j] for j in range(9) if j%3)//9
        for z in (1,2,4,5)]==[24,36,20,6]
assert sum(D.values())==1158
```
The count concerns the nontranslation sector, not the total cycle count of the 81-site digraph.
