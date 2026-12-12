# A literal two-axis exit and a mirrored nine-fill port

The [four-axis selector minimum](kaczynski_gilbreath_four_axis_selector_minimum_20261212.md) excludes single-mark renewal on a four-fill decagon. The following decagon has two exit marks whose full connection lies on a two-axis seam, disjoint from the entrance axis:

```
0000 0111 1002 1021 1211 2001 2012 2102 2110 2222
3002101132
3002102231
0032131132
0032132231
```

Entrance is (2001, axis 3), used by the last two fills. The joint exit is (1002, axis 0) and (2102, axis 1), used only by the first. The shared suffix is 02. Removing the two exit lines leaves seam mask {0002,2202}; the common auxiliary 2002 cancels. Equivalently the eight punctured boundary flags have a unique eight-triangle fill with this seam mask.

## Two-unit locality at the chordless bound

Let a chordless zero-XOR boundary of N flags lie in a union of charts with a shared coordinate set, disjoint private coordinate sets, and all other coordinates fixed to marked values. If its minimum in the pure-tensor block is at most N+2, every minimum stays in the charts.

Contract onto each arm with independent random linear functionals sending outside marked values to 1. A private-direction line outside the union contributes at most one half to the expected total of interior line counts across all projections, since it survives in at most one arm and has a nonmarked fixed value outside it (or its axis is in no arm). A shared-direction line with nonmarked values in k private blocks contributes at most k/2^(k-1)<=1 (zero for k=0), as for the [one-unit proof](hadamard_gilbreath_tensor_multiaxis_seam_one_unit_locality_20261212.md). Each projected arm still sees its full off-seam boundary and needs at least one interior triangle per flag. In the application here all boundary flags are off-seam; the same assertion holds with seam boundary if the total projected lower bound remains N. Thus there are at most four exterior private-direction lines. Also at most two lines avoid the boundary entirely, since by chordlessness every boundary flag requires its own line. In particular at most two exterior shared-direction lines occur.

An exterior shared-direction line has all three points outside the charts. Its incidence is supported on three different positions of the shared coordinates. Every exterior private line has at least two exterior points, all at one shared-coordinate position. If only one exterior shared-direction line occurs, each of its three positions needs at least two private repairs. For two such lines with distinct shared-coordinate supports, at least four positions have a single exterior point, again requiring two repairs each. If the lines have identical shared-coordinate supports, each of three positions needs a private repair and at least two positions must have exactly one. At these positions, the unique repair must join the two identical-pattern exterior points to a third, interior point. Those interior points lie on a shared-coordinate line and at most one is in the chordless boundary. Hence the two exterior shared-direction lines and at least one repair avoid the boundary, impossible.

With no exterior shared-direction lines, the at most four exterior private lines must cancel their exterior points in each position, with at least two distinct intersections per line. Three distinct mutually intersecting coordinate lines must be concurrent; a fourth line cannot meet two of those concurrent lines away from their common point, since such two points differ in two coordinates. The only possibility is therefore exactly four lines on a coordinate rectangle, each meeting its two neighbors at exterior points. Their XOR equals that of two lines on the remaining row and column (the XOR of all six lines of a ternary coordinate plane is zero). Replacing four lines by two contradicts minimality.

## Mirrored gluing

Glue two punctured decagons in fresh disjoint private axes on their common 3x3 seam. On the second copy, swap 0 and 1 in seam axis 0, and swap 1 and 2 in seam axis 1. The swaps fix both exit lines and send the exit contact pair 10,21 to 00,22. The exterior boundary has 16 flags, is chordless, and has XOR zero: the two removed pairs have the same tensor sum.

With seam bit 3a+b at cell ab, the left arm's non-seam triangle signatures are:
- cost 8: 257 once;
- cost 9: 328 and 193 once each;
- cost 10: 136 once and 257 eight times.

The right table is the label-swapped table. At cost 16 the two shortest masks disagree; cost 17 is excluded by parity. At cost 18 the join has exactly **nine** solutions. Of them, four use no seam triangle, four use one, and one uses two. The active seam line masks are 73 and 448. For each line, independently, pay in the left chart, in the right chart, or on the seam. The two-unit locality theorem makes this a whole-block count, not just a chart-truncated count. This demonstrates an exact two-axis transport but not yet a one-mark renewal.

## Replay of local tables
```python
from itertools import product,combinations
from collections import Counter,defaultdict

W=[''.join(x) for x in product('012',repeat=4)]
bit=lambda x:1<<int(x,3)
sm=lambda X:sum(bit(x) for x in X)
seam=[x for x in W if x.endswith('02')]
S=sm(seam)
compact=lambda x:sum(1<<i for i,w in enumerate(seam) if bit(w)&x)
U='0000 0111 1021 1211 2001 2012 2110 2222'.split()
f=lambda w:'102'[int(w[0])]+'021'[int(w[1])]+w[2:]
def line(w,j):return sm(w[:j]+c+w[j+1:] for c in '012')
def modes(U):
    B=sm(U); E=[[line(w,j) for j in range(4)] for w in U]
    T=[line(w,j) for w in W for j in range(4) if w[j]=='0']
    L=[t for t in T if not t&~S]
    T=[t for t in T if t&~S and not t&B]
    extra=[defaultdict(list) for _ in range(3)]
    extra[0][0]=[0]
    for p in T: extra[1][p&~S].append(p&S)
    for p,q in combinations(T,2):extra[2][(p^q)&~S].append((p^q)&S)
    M=[Counter() for _ in range(3)]
    for J in product(range(4),repeat=len(U)):
        x=B
        for row,j in zip(E,J):x^=row[j]
        for c in range(3):
            for z in extra[c][x&~S]:M[c][compact((x^z)&S)]+=1
        for row,j in zip(E,J):
            for a,b in combinations(range(j+1,4),2):
                z=x^row[a]^row[b]
                if not z&~S:M[2][compact(z)]+=1
    return M,list(map(compact,L))

X,L=modes(U);Y,_=modes(list(map(f,U)))
assert X==[{257:1},{328:1,193:1},{136:1,257:8}]
Q=[[0],L,[a^b for a,b in combinations(L,2)]]
assert not sum(a*Y[0][x] for x,a in X[0].items())
H=Counter()
for i in range(3):
    for j in range(3-i):
        k=2-i-j
        for x,a in X[i].items():
            for q in Q[k]:H[k]+=a*Y[j][x^q]
assert H=={0:4,1:4,2:1}
```
