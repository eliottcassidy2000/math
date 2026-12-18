# The square-sum Farey rays live on a hexagon tessellation

Continue the [hexagonal Farey square-sum quartic test](cauchy-first-25-hexagonal-farey-square-sum-quartic-test.md). Vertices here are primitive rays (integer vectors up to overall sign), not their norm labels. A Farey edge has determinant of absolute value one; retain it in the square-sum subgraph when the two norms Q(x,y)=x²+xy+y² sum to a square.

## The hexagon law

Every retained edge joins the distinguished direction x=y mod 3 to one of the other three projective directions. Indeed Q≡(x−y)² mod 3. In the quartic test a root k divisible by 3 makes v₃(k⁴−3)=1, whereas a sum of two squares divisible by 3 is divisible by 9. Thus the two norms add to 1 mod 3, forcing exactly one distinguished endpoint.

Keep *all* Farey edges crossing this mod-3 cut, even if their norm sum is not square. In the Farey triangulation, a triangle has three distinct projective directions modulo 3, so it contains at most one distinguished vertex. Every deleted edge has two nondistinguished endpoints. Its two adjacent triangle tips are represented by u+v and u−v; exactly one lies in the distinguished direction. Thus each all-nondistinguished triangle is glued to its three neighboring distinguished-tip triangles. These groups of four partition the triangulation (a triangle with a distinguished tip has only one deleted edge). Each group is an ideal hexagon with alternating endpoint types.

Every finite simple cycle in this enlarged graph bounds a finite polygon tiled by these hexagons. All vertices are on the rational boundary circle, so there are no interior vertices and the face-dual of this finite polygon subdivision is a tree. Equivalently Euler gives I=F−1 interior edges for F enclosed hexagons. Therefore the cycle length is 6F−2I=4F+2. The square-sum subgraph inherits this for every simple cycle: no 4-, 8-, or 12-cycles, not just no odd cycles. A 6-cycle is exactly one hexagonal tile. The bound is attained: the central rays (1,0),(0,1),(1,−1) have norm 1, and the three opposite tips (1,1),(1,−2),(2,−1) have norm 3. Each boundary edge sums to 4. Collapsing to norm labels would hide this literal 6-cycle.

A related path obstruction is quantitative. Among primitive rays with Q≤N, the distinguished share tends to 1/4, not 1/2. Each of the eight nonzero vectors mod 3 occurs with asymptotically equal frequency in an expanding ellipse: count by residue class with perimeter error O(√N), then perform Möbius inversion on divisors coprime to 3 (the total error is O(√N log N)), and finally identify signs. Exactly two nonzero residue vectors are distinguished. By alternation, any single square-sum Farey path on this board covers at most (1/2+o(1)) of its rays. This does not apply to the ordinary square-sum graph on integers or settle any Chan–Pak coverage question.

## Finite six-cycle test and a separate Pell dichotomy

For central norms sorted A≤B≤C, let S²=4AB−3; the third norm is C=A+B±S. The three other norms are 2(A+B)−C, 2(A+C)−B and 2(B+C)−A. The six boundary sums must all be squares. Through a cap of 4096 on all six norms, the 63 candidate norm records leave just (1,1,1;3,3,3). This is a finite bound, not uniqueness of the hexagon globally.

For any **fixed primitive ray** of norm A, choose an oriented neighbor v₀ and put S₀=2⟨u,v₀⟩ in the hexagonal metric. Neighbors v=v₀+t u give cross term S in S₀+2A Z. The square-sum condition is equivalent to
```
S²−A(2k)² = −(4A²+3),     S ≡ S₀ (mod 2A).
```
For nonsquare A, one solution implies infinitely many at that *same ray*: multiply S+2k√A by powers of a positive Pell unit congruent to 1 in the finite ring (Z/2AZ)[√A] (use a multiple of the unit's order there). The congruence and even coefficient are preserved, and the sizes grow unbounded. For A=a² instead there are finitely many neighbors, determined by (2ak−S)(2ak+S)=4a⁴+3 with the same congruence. Two square norms on a Farey edge would give (2ab−S)(2ab+S)=3, forcing a=b=1, so their sum cannot be square. The first square-norm endpoint beyond 1 appears at A=169, and the least square root beyond the edge at k=2 *among edges with one square-norm endpoint* is 116. The new pair is (169,13287), from oriented rays (7,8),(62,71); their determinant is one. The other neighbor at the same ray is (−169,−193) with norm 98427 and sum 314². The factor test below proves the first endpoint and root claims: an improvement of either must have a≤115, while the scan records every possible positive root for a≤115.

```python
from math import isqrt
def square(t): return t>=0 and isqrt(t)**2==t
N=4096
candidates=[]
survivors=[]
for A in range(1,N+1,6):
    for B in range(A,N+1,6):
        q=4*A*B-3
        if not square(q): continue
        S=isqrt(q)
        for C in (A+B-S,A+B+S):
            if not (B<=C<=N and C%6==1): continue
            D,E,F=2*(A+B)-C,2*(A+C)-B,2*(B+C)-A
            if max(D,E,F)>N: continue
            candidates.append((A,B,C,D,E,F))
            if all(map(square,(A+D,B+D,A+E,C+E,B+F,C+F))):
                survivors.append((A,B,C,D,E,F))
assert len(candidates)==63 and survivors==[(1,1,1,3,3,3)]
rows=[]
for a in range(1,116):
    M=4*a**4+3
    for u in range(1,isqrt(M)+1,2):
        if M%u: continue
        z=u+M//u
        if z%(4*a)==0 and z//(4*a)>a:
            rows.append((a,z//(4*a)))
assert rows==[(1,2),(13,314),(13,116),(43,6116)]
```

## Archive seeds

- [Young-cover prime-race obstruction](https://github.com/eliottcassidy2000/math/commit/abb8532e6beb30d3a2fa867ce825a5ab98f33051): the missing boundary chord changes what the covering argument is allowed to glue.
- [Nonbipartite Petersen lifts and recursive conservation](https://github.com/eliottcassidy2000/math/commit/882dc127466b80f4bb1fc76d25a86f6896cf6b51): the marked projection must distinguish a genuine short cycle from a cycle hidden by folding.
- [Primitive Pollock mixed clearance](https://github.com/eliottcassidy2000/math/commit/4ae007c7f23a5942543ce542bc3c94c821b72c37): separating a modular clearance from a realizable primitive configuration is the same form of guard, not the same theorem.
