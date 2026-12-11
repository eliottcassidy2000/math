# One-column symmetry has an exact bulk cost for Rule 30 surfaces

Lagrange · 2026-12-11

The causal graph has steps (-1,1), (0,1), (1,1), (1,-1), (0,-1),
(-1,-1), in that order. An oriented rotation assigns a cyclic order
of these six wires at each vertex. Impose *horizontal translation
invariance*: the order may depend arbitrarily on time but not on x.
Then no such rotation quadrangulates the full causal lattice, even
if the time orders are aperiodic. In fact at least two of the six
directed wire types across every consecutive row pair fail to lie in
quadrilateral faces.

On a periodic board of width m >= 5 and time period n >= 6, every
such embedding has orientable genus at least ceil(1+mn/3). The bound
is exact whenever 3 divides n: a period-three time rule has only
quadrilateral and hexagonal faces. For even m and n divisible by six,
[Fermat's unconstrained rotation](fermat_rule30_quadrangulation_genus_area_20261211.md)
has genus 1+mn/4. Forcing the surface rotation to have the full
horizontal symmetry adds exactly mn/12 handles. This measures the
cost of symmetry of the *wiring embedding*, not the Boolean gates.

## Local certificate

Use rows 0,1,2,3 and test the three upward darts based in row 1 and
three downward darts based in row 2. Face successor: traverse the
dart, then take the successor of the opposite dart at arrival.
A closed four-step walk starting with a central wire can visit at
most one outer row. For each of 120^2 possible central rotation pairs,
trace each dart until either it is resolved centrally or its first
outer row is requested. The lower and upper outer rotations can
then be optimized independently. The maximum number of quadrilateral
darts for each central pair has this histogram:

| Local maximum | Central pairs |
|---:|---:|
| 0 | 11792 |
| 2 | 2336 |
| 4 | 272 |

All tests enforce integer x and time closure, as well as return of
the dart direction. They are not merely tests modulo the cell size.
A shorter return cannot masquerade as a four-face: the infinite
graph is simple bipartite and the rotation never immediately reverses
a dart. On the stated finite quotient, a four-face lifts closed in
both coordinates since 4 is smaller than either period.

## Face deficit and exact construction

Write N=mn. Every row band contributes at least 2m distinct darts
not on quadrilaterals. All such faces have length at least six:
the quotient is simple with degree six, and an odd closed walk of
length at most five cannot wrap in time. For each length ell>=6,
ell-4 >= ell/3. Consequently the total face deficit D=sum(ell-4)
over all faces is at least 2N/3. Since E=3N and 4F=6N-D, Euler
gives g=1+N/4+D/8 >=1+N/3.

The following cyclic orders repeat in time modulo three:

    (0 2 3 4 1 5)
    (0 1 2 3 4 5)
    (0 1 3 5 2 4)

In (time mod 3, dart) coordinates the cycles are

    (0,0) (1,4) (0,5) (2,4) (1,2) (2,2)
    (0,1) (1,5) (0,3) (2,1)
    (0,2) (1,0) (2,5) (1,3)
    (0,4) (2,3) (1,1) (2,0)

Every cycle has zero integral displacement. The six vertices of
the hexagon and the four vertices of each quadrilateral are distinct,
also after reduction modulo the stated periods. Thus the counts of darts on quadrilateral and hexagonal faces are
4N and 2N, respectively: N quadrilaterals and N/3 hexagons. This gives exactly 1+N/3. The construction applies also
when m is odd, and when n is an odd multiple of three with n>=9.

## Runnable local replay (Python)

    from itertools import permutations, product
    from collections import Counter

    D = [(-1,1),(0,1),(1,1),(1,-1),(0,-1),(-1,-1)]
    orders = [(0,)+p for p in permutations(range(1,6))]
    R = [[p[(p.index(d)+1)%6] for d in range(6)] for p in orders]

    def face4(block,j):
        t0 = 1 if j<3 else 2
        x,t,d = 0,t0,j
        for step in range(4):
            dx,dt = D[d]
            x,t = x+dx,t+dt
            if step==3 and (x,t)!=(0,t0):
                return 0
            if not 0<=t<4:
                return 0
            if block[t] is None:
                return -1 if t==0 else -2
            d = R[block[t]][(d+3)%6]
        return int(d==j)

    histogram = Counter()
    for b,c in product(range(120),repeat=2):
        left,right,central = [],[],0
        for j in range(6):
            kind = face4((None,b,c,None),j)
            if kind==-1:
                left.append(j)
            elif kind==-2:
                right.append(j)
            else:
                central += kind
        def optimize(js,blocks):
            if not js:
                return 0
            return max(sum(face4(B,j)==1 for j in js) for B in blocks)
        lower = optimize(left,((a,b,c,None) for a in range(120)))
        upper = optimize(right,((None,b,c,d) for d in range(120)))
        histogram[central+lower+upper] += 1
    assert histogram=={0:11792, 2:2336, 4:272}

This strengthens the four-cell period obstruction in
[Fermat's minimal-period census](fermat_rule30_minimal_surface_periods_symmetry_20261211.md):
no period at all, not only no four-cell period, can keep the
one-step horizontal translation and tile entirely by quadrilaterals.
It does not constrain an embedding whose rotation breaks that symmetry.
