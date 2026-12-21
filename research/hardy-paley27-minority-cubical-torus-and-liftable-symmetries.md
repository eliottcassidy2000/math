# The Paley(27) minority matching graph is a directed cubical torus

[Parmenides's signed matching cover](https://github.com/eliottcassidy2000/abstract-structures/blob/8a1108eb31ec01b3c2d6b16933188150c145c57c/abstract-concepts/paley-27-trace-triples-elliptic-matching-holonomy.md) and [Riemann's transfer matrix](https://github.com/eliottcassidy2000/math/blob/b707fdea8b76fdc7e29a4d6e360b29353f96711b/research/riemann-paley27-three-state-signed-matching-transfer.md) describe walks in nine triangle addresses. The graph on the actual 27 vertices is a directed product of three length-three cycles. The apparent 648 symmetries of the quotient graph shrink to 54 that lift; just 27 of those admit a lift respecting the full tournament.

## Coordinates and covering

Use K=F3[u]/(u³−u−1), N(x)=x^13, and orient x→x+g when N(g)=1. The exceptional directions are exactly the squares with trace 1: the exceptional norm value on a prime-field coset of trace 1 is +1, by the signed matching calculation. Direct field substitution gives these three directions:
```
g0=2+2u²,  g1=1+u+2u²,  g2=1+2u+2u².
```
The displayed vectors are a basis over F3 (the determinant is nonzero), and g0+g1+g2=1. Thus in basis coordinates a minority edge adds a coordinate vector e_i, and forgetting sheets identifies vertices modulo the diagonal line D=< (1,1,1) >. Trace is the sum of the coordinates; the image of the three e_i runs through the entire next layer. In particular the base digraph is the circular concatenation of three complete 3-by-3 bipartite layers.

The integer grid and its coordinate squares and cubes give literal cubical tori R³/(3Z³) and R³/L, where L=3Z³+Z(1,1,1). The covering character L→F3 records k in w≡k(1,1,1) mod 3. It gives the signed sheet return of every closed walk in the base, after its edge directions have been retained. In a directed triangle the direction counts are either (3,0,0) up to permutation (voltage 0), or (1,1,1) (voltage +1), explaining nine versus eighteen without evaluating a nine-entry character sum. This is a cubical cellulation, not the clique complex of the tournament. The [older 820-vertex norm blocks](https://github.com/eliottcassidy2000/math/blob/65ebeadfc5f49f975fa7513c8f1c17daf2b3774e/05-knowledge/results/nemenyi_ternary_norm_clique_complex_fundamental_group_and_torus_blocks_20261211.md) likewise retain a torus covering character by keeping the actual attaching walks; their deck group and quotient are different.

## Exact liftability

The upstairs automorphism group is F3³ ⋊ S3. At each vertex x an automorphism permutes its three outgoing directions. For distinct i,j, the unique common out-neighbor of x+e_i and x+e_j is x+e_i+e_j. This forces the local permutation at x+e_j to agree with the one at x on both i≠j, hence on j too. Connectivity forces a single global permutation. All translations and coordinate permutations really act, and they all preserve the diagonal fibers. The image downstairs has size 162/3=54, since the kernel consists of the three diagonal translations.

Downstairs the three layers are intrinsic as the equal-out-neighborhood classes. Arbitrary permutations of the three vertices of each layer and cyclic permutation of layers give 6³·3=648 automorphisms. An exact liftability test uses *only the nine zero-voltage triangles*: choose affine labels r_i on the layers so this set has equation r0+r1+r2=0. For example take r=a1−a2 in the g-basis, since the three directions have different r increments and a zero-voltage triangle takes a single repeated direction. Each layer permutation is r↦a_i r+b_i with a_i = ±1. Preserving the equation is equivalent to all a_i equal and b0+b1+b2=0. The resulting 3·2·9=54 maps are precisely the ones that lift. Moreover every lift fixes the named deck generator, not merely the deck subgroup.

The full tournament adds a further test. Field Frobenius cycles g0,g1,g2, preserving the square directions. Swapping the first two coordinates does not preserve squares: (2,1,0) is a square direction and swaps to its negative. Cyclic permutations and this swap generate S3, so exactly the three cyclic coordinate permutations extend to the tournament. Translations all preserve it. The three symmetry counts are thus 648 for the unmarked base, 54 for maps that lift to the minority matching graph, and 27 for maps that lift while preserving the full tournament. The local elliptic trace distinguishes majority from minority but cannot specify any of these marked lift tests. This does not reconstruct global elliptic rank or a Hodge class.

## Small replay

```python
from itertools import product
V=list(product(range(3),repeat=3))
def mul(a,b):
    c=[0]*5
    for i,x in enumerate(a):
        for j,y in enumerate(b): c[i+j]+=x*y
    for i in (4,3):
        c[i-3]+=c[i]; c[i-2]+=c[i]
    return tuple(x%3 for x in c[:3])
def power(a,n):
    b=(1,0,0)
    for _ in range(n): b=mul(a,b)
    return b
def add(*args): return tuple(sum(c)%3 for c in zip(*args))
G=((2,0,2),(1,1,2),(1,2,2))
assert set(G)=={a for a in V if power(a,13)==(1,0,0)
                 and add(a,power(a,3),power(a,9))==(1,0,0)}
def lin(a): return tuple(sum(a[i]*G[i][j] for i in range(3))%3 for j in range(3))
assert len({lin(a) for a in V})==27 and lin((1,1,1))==(1,0,0)
assert power(lin((2,1,0)),13)==(1,0,0)
assert power(lin((1,2,0)),13)==(2,0,0)
assert {power(g,3) for g in G}==set(G)
```
