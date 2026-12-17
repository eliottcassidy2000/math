# The Golden Geodesic read and write distances at every subdivision frequency

Griff Gurwell's *The Golden Geodesic as a Spherical Computer* (11 December 2026, second revision), §§6–7, reports primal and dual antipodal distances 300 and 601 for the class-I frequency-120 icosahedral subdivision. In its projective-quotient cycle model these are respectively the minimum odd write and the minimum exact parity-read support. Here both distances extend to **every frequency** f≥1:

    W(f) = ceil(5f/2),
    R(f) = 5f + [f is even].

In particular under straight midpoint subdivision W(2f)=2W(f)−[f is odd], while R(2f)=2R(f)+1−2[f is even]. Thus the dyadic recursion preserves the leading scale but not naive length doubling. This is a result about the binary global bit and the unweighted graphs. It is not a hardware robustness claim, a physical spherical length calculation, or a test of the attached paper's pooling experiment.

## A single continuous norm certificate, independent of f

Use the unprojected piecewise-flat icosahedron and on each parent triangle measure a vector in barycentric increments (a,b,c), a+b+c=0, by max(|a|,|b|,|c|)= (|a|+|b|+|c|)/2. The norm gives one parent edge length 1 and each fine edge length 1/f. The local norms agree under reflection across a glued edge. The global shortest antipodal distance in this norm is 5/2, and **every** point attaining it has a barycentric coordinate equal to 1/2 in some parent triangle containing it. Below is a finite certificate for this continuous assertion; the number of computations does not depend on f.

For any fixed parent face, map every icosahedral vertex to a vertex of that face, fixing its three vertices, and extend affinely face by face. This map never increases length: the barycentric norm is half the ℓ¹ norm, and the induced linear map groups barycentric coordinates by a vertex map. Thus any excursion out of a face, with endpoints in that face, can be replaced by a straight segment no longer than the excursion. Given a path between a point in a chosen parent face and its antipode, choose a no-longer polygonal representative with the fewest parent-face visits. A repeated face could be removed by the retraction and straight replacement. Consecutive faces may be taken edge-adjacent: at a shared vertex insert any intervening edge-adjacent zero-length visits. This also allows prescribed first and last faces at a boundary endpoint. Minimization may be done over finite edge-adjacent galleries with polygonal paths; every segment crossing at a vertex can be encoded in that class without changing length. One representative starting face suffices by icosahedral symmetry.

There are 780 simple **ordered parent-face galleries** from that face to its opposite. For each gallery let the first two barycentric coordinates of the start vary, put its antipodal coordinates at the end, and give each intervening seam its own scalar in [0,1]. For each face introduce a nonnegative segment length t and require that the signed change of each barycentric coordinate is ≤t. This linear program is exactly the minimum norm length of a path in that gallery. The replay checks exact rational dual inequalities for every gallery: the minimum lower bound is 5/2; only six galleries can attain it; in each of those the equality constraints force one of the start coordinates to be 1/2. The floating solver only proposes multipliers, which are rounded to rationals and verified against the original inequalities. This is a certificate of the lower bound and equality condition, not an extrapolation from tested mesh sizes. The primal construction below realizes length 5/2 for even f.

## Primal upper bound with a parity-controlled gallery

Number parent faces as in the replay. Use gallery (0,1,4,18,9,6). Write f=2n+ε with ε in {0,1} and take barycentric coordinates in units 1/f. Give the start first two coordinates (0,n); the end is its antipode. At each of the five crossings put weight n on the smaller labeled vertex of the seam and f−n on the other. The six within-face distances in fine edge units are

    (n+ε, n+ε, n, n+ε, n, 0).

This is checked by the barycentric max formula (or substituting n and ε separately into the replay's inequalities). For integer barycentric positions, a shortest within-face walk transfers arbitrary unit mass from a surplus coordinate to a deficit coordinate until none is left, so these distances are attained by actual fine edges. They sum to 5n+3ε=ceil(5f/2). The norm certificate supplies the reverse bound.

## Dual bound and exact lift

Represent each fine triangle by its centroid. A single dual step has norm length 2/(3f). Two consecutive dual steps can be replaced by a path of length ≤1/f: unfold the three successive triangles into one triangular tiling. Unless the steps backtrack, the first and last triangles have the same orientation, and their centroids differ by a single fine edge vector; the straight segment lies in the three-triangle chain. These short segments compose along named centroids, including across parent seams. For a dual path of length l between antipodes this bounds its norm length by l/(2f)+[l is odd]/(6f). Thus l≥5f. If f is even and l=5f, equality forces the starting centroid to have a barycentric coordinate 1/2, but its barycentric coordinates multiplied by f all have fractional part 1/3 or all have fractional part 2/3. That rules out l=5f when f is even.

For the matching upper bound use gallery (0,11,10,13,15,6). Write fine centroid coordinates as integer numerators over 3f. Let (A,B)=(3n−2,3n+1) for f=2n, or (3n+1,3n+1) for f=2n+1. The entry and exit coordinates, in increasing parent-vertex order, are

| Parent face | Entry | Exit |
|---|---|---|
| 0 | (1,A,B) | (1,A,B) |
| 11 | (A,1,B) | (A,B,1) |
| 10 | (A,B,1) | (1,B,A) |
| 13 | (1,B,A) | (B,1,A) |
| 15 | (B,A,1) | (A,1,B) |
| 6 | (1,A,B) | (A,1,B) |

Each crossing moves between two edge-sharing small triangles: at the seam coordinate 1 disappears and the new opposite coordinate is 1, with the common vertex coordinates unchanged. The last centroid is the antipode of the first. Each within-face endpoint is an upward small triangle, hence its coordinates have form 3i+1 with nonnegative integer indices i summing to f−1. Transferring one unit between two of these indices connects the two upward triangles through the common downward triangle (its own indices are the coordinatewise minimum). This yields an actual dual route of cost twice the number of transfers. The within-face sum is 10n−4 for even f and 10n for odd f. Adding the five seam crossings gives 5f+1 or 5f as claimed.

The projective-quotient interpretation uses the same marked orientation double cover as Gurwell's construction. An odd primal circulation must contain an odd route, and every such route lifts from a vertex to its antipode. The primal upper route projects to an odd circulation (any cancellation cannot beat the lower bound). The dual argument applies to a parity reader, whose support is a dual cycle representing the nonzero class under the mod-two intersection pairing. Thus the graph calculations price the two operations in that model, and distinguish a geometric refinement from simple repackaging of an observation bank.

## Exact rational verification of the fixed continuous certificate

```python
from fractions import Fraction as Q
from itertools import combinations
from scipy.optimize import linprog
A=[3,2,1,0,7,6,5,4,11,10,9,8]
F=[(0,2,8),(0,2,9),(0,4,6),(0,4,8),(0,6,9),
   (1,3,10),(1,3,11),(1,4,6),(1,4,10),(1,6,11),
   (2,5,7),(2,5,8),(2,7,9),(3,5,7),(3,5,10),
   (3,7,11),(4,8,10),(5,8,10),(6,9,11),(7,9,11)]
G=[[] for _ in F]
for i,j in combinations(range(20),2):
    if len(set(F[i])&set(F[j]))==2:G[i].append(j);G[j].append(i)
def paths(path):
    if path[-1]==6: yield path
    else:
        for j in G[path[-1]]:
            if j not in path: yield from paths(path+[j])
def setup(path):
    R=len(path);n=2*R+1
    nodes=[{0:([0,1],0),2:([1,1],0),8:([0,-1,1,-1],1)}]
    for i,(g,h) in enumerate(zip(path,path[1:])):
        u,v=sorted(set(F[g])&set(F[h]))
        nodes.append({u:([i+2,1],0),v:([i+2,-1],1)})
    nodes.append({A[v]:z for v,z in nodes[0].items()})
    H=[[1,1]+[0]*(n-2)];b=[1]
    for i,g in enumerate(path):
        for v in F[g]:
            for s in (-1,1):
                row=[0]*n;row[R+1+i]=-1;rhs=0
                for sign,node in ((s,nodes[i]),(-s,nodes[i+1])):
                    vec,c=node.get(v,([],0));rhs-=sign*c
                    for j,t in zip(vec[::2],vec[1::2]):row[j]+=sign*t
                H.append(row);b.append(rhs)
    return H,b,[0]*(R+1)+[1]*R
def cert(H,b,c):
    s=linprog(c,A_ub=H,b_ub=b,bounds=(0,None),method="highs")
    assert s.success
    y=[Q(float(v)).limit_denominator(256) for v in s.ineqlin.marginals]
    assert all(v<=0 for v in y)
    assert all(sum(a*v for a,v in zip(col,y) if a)<=cj for col,cj in zip(zip(*H),c))
    return sum(a*v for a,v in zip(b,y))
n=w=0
for path in paths([0]):
    H,b,c=setup(path);v=cert(H,b,c);n+=1
    if v>Q(5,2):continue
    assert v==Q(5,2);w+=1
    H=H+[c];b=b+[Q(5,2)]
    expr=[[1,0],[0,1],[-1,-1]]
    for j,L in enumerate(expr):
        L=L+[0]*(len(c)-2);offset=int(j==2)
        lo=offset+cert(H,b,L);hi=offset-cert(H,b,[-a for a in L])
        if lo==hi==Q(1,2):break
    else: raise AssertionError(path)
assert (n,w)==(780,6)

```
