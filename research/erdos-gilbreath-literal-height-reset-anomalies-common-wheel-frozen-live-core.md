# Literal-height prime residue controls: reset anomalies, common-wheel frozen seams and live-core counts

2026-12-22. Extends [Shannon's marked-height finite reset observation and primorial bracket](https://github.com/eliottcassidy2000/math/blob/d78a73160aca385f2b666d6ff53508fcf1fad912/research/shannon-gilbreath-all-prime-residue-mask-signed-primorial-bracket.md), alongside the synthetic comparison-sign analysis. The graph keeps actual ±H and 0 second-difference choices, not simply a nonzero residue bit. This is a necessary residue model when H is coprime to the wheel and all primes exceed its prime factors.

## 1. Exact-length reset is not directed diameter

Scale residues by (2H)^(-1) when H is coprime to the odd modulus. The state is (a,b), both units, and the allowed transitions are
```
(a,b) -> (b,2b-a+δ), δ in {-1,0,1}, provided the new entry is a unit.
```
For one prime p, iterating exact-length reachable bitsets gives the following first all-to-all reset lengths T(p). No shortest-distance substitution was made.

| p | T(p) | starting pairs still missing some endpoint at T-1 |
|---:|---:|---:|
|3|2|4|
|5|5|6|
|7|6|16|
|11|9|10|
|13|10|4|
|17|12|24|
|19|13|30|
|23|15|42|
|29|18|106|
|31|19|82|
|37|22|196|
|41|24|266|
|43|25|220|
|47|28|4|
|53|31|6|
|59|34|8|
|61|34|818|
|67|37|860|
|71|40|4|
|73|41|4|
|79|43|1144|
|83|46|6|
|89|49|12|
|97|53|6|

The finite pattern T=(p+7)/2 first observed at p=11..41 survives p43, then FAILS at p47. In fact p47 has directed diameter 27 but exact reset time 28. The pair (9,5)->(43,16) has a legal 26-step route, NO 27-step route, and a 28-step route. This distinguishes a shortest path from the synchronized seam needed in a fixed-height strip. At p53 even the directed diameter is 31, one above the earlier pattern.

### Small independent obstruction receipts

For the p47 pair just named at length27, velocity changes from -4 to +20 (mod47), hence the signed controls sum to +24 or -23. Express every such control word as δ_i=sign(1-e_i), with e_i in {0,1,2}; the total defect is 3 for + and 4 for -. Enumerating only these sparse defects gives:
```
p=47, t=27, sign +: 3627 words, 61 hit the marked end ignoring nonunits, NONE avoid zero.
p=47, t=27, sign -: 26676 words, 513 hit the marked end ignoring nonunits, NONE avoid zero.
p=53, t=30, start (1,1), end (2,29), sign +: 4930 words, 74 hit the end, NONE avoid zero.
p=53, t=30, same endpoints sign -: 40020 words, 828 hit the end, NONE avoid zero.
```
For p53 net velocity can be +27 or -26, so the same defect totals 3 and 4 apply. First forbidden-zero times in the p53 plus case are 1:1,11:5,14:14,16:1,22:53; minus case 1:718,2:101,3:5,12:4. These witnesses are rigorous finite counterexamples to the simple reset formula, not asymptotics.

There is an elementary **uniform exact-length reset upper bound** T(p)<=2(p-1)+4sqrt(p-2) (round down the RHS since T is integer). From any state, write velocity b-a as a signed integer of magnitude <=(p-1)/2. Reduce its magnitude by one at each step. If the proposed next residue would be zero, coast for one step instead: in the positive-velocity case b+v-1=0, coasting reaches 1, and the next deceleration reaches v, nonzero. The negative case is its reflection. Thus each successful reduction costs <=2 steps, so a rest state is reached in <=p-1. Reverse a similar path from the reversed target. To join the two rest states (a,a),(b,b), use representatives a,b in 1..p-1 and move monotonically along that interval. For any integer square j², accelerating j times and decelerating j times in the appropriate direction gives displacement j², with no wrap and rest at the endpoint. By the four-square theorem decompose |a-b| into at most four squares; Cauchy gives total time <=4sqrt(|a-b|). All intermediate points stay in the unit interval of representatives. Wait at a rest self-loop for any missing number of steps to achieve a common length. This proves the uniform bound; it is not claimed sharp.

## 2. Common-wheel reset fails already at 15

The same control δ must be chosen in every prime coordinate. For a squarefree odd wheel W, let U be its unit group. Even if every individual prime graph resets, the synchronized graph on U² need not connect.

At W=15 the two states (4,4) and (11,11) have **only the 0 self-loop**: both neighboring residues are nonunits. Thus a frozen constant-gap shore cannot leave its current residue using any allowed ± unit acceleration. There is also a closed four-state island consisting of (7,7),(7,8),(8,7),(8,8), with the only nontrivial transitions
(7,7)->(7,8)->(8,8)->(8,7)->(7,7)
and rest loops at (7,7),(8,8). The other 58 states form one strongly connected component. No common all-to-all reset length exists, despite prime 3 and prime 5 individually resetting in two and five steps.

At W=105 there are actual dead-end states, since three different primes can block the three choices independently. For example choose the center c (the proposed zero-acceleration next residue) by CRT with c-1=0 mod3, c=0 mod5, c+1=0 mod7; choose two units a,b with 2b-a=c separately at each prime and combine. Then no legal outgoing transition exists.

## 3. Exact outgoing spectrum and frozen-rest density

For any p|W and desired c=2b-a, there are p-1 pairs (a,b) of nonzero residues over F_p for c=0, and p-2 for any other c (exclude the unique b giving a=0). For a subset S of the three controls, the number of states permitting ALL controls in S is therefore
```
F_W(S)=product_(p|W) [(p-1)^2 - (p-1)1[0 in S] - (p-2)|S\{0}|].
```
This is an exact CRT factorization of intersections of control choices, not of paths. By Boolean-lattice inclusion-exclusion the number of states permitting exactly T is sum_(S superset T) (-1)^(|S|-|T|) F_W(S). In particular the live-choice degree histogram at wheels 3,15,105,1155 is
```
W       outdegree 0  outdegree 1   outdegree 2   outdegree 3
3       0            0             4             0
15      0            26            38            0
105     136          1198          970           0
1155    24652        126658        79090         0
15015   4971476      18593594      9612530       0
```
Because p=3 is included and at most two controls survive there, no triple intersection exists. Write W_y for the odd primorial. Under the uniform choice of (a,b) among U², each single-control survival probability is a product asymptotic to a positive constant/log y, and each distinct pair to a positive constant/(log y)^2, by Mertens' product theorem (each local factor is 1-|S|/p+O(p^-2)). Thus the fraction with ANY legal successor is asymptotically C/log y for an explicit positive Euler-product constant; the dead-end fraction tends to one. This is a raw state distribution, NOT an empirical distribution of prime gaps.

For rest states (a,a), one control 0 always survives. Counting those with both signs blocked is even simpler:
```
frozen rests=phi(W)-2 product_(p|W)(p-2)+product_(p|W)(p-3).
```
Restricting to odd primorial wheels containing 3, the last product vanishes, and the rest states from which a nonzero acceleration is *possible at all* are exactly 2 product(p-2). Their fraction tends to zero at rate 1/log y. Counts frozen at W15,105,1155 are 2,18,210. In the physical prime model with constant gap divisible by W, a literal next nonzero height change H cannot occur at one of those frozen normalized residue states. Moreover p3 forces its sign uniquely whenever it is possible. This is a coarser-data filter using a single residue and the constant gap mark, rather than all unknown future signs.

## 4. Whole live-core census (much smaller than raw one-step state inventory)

A state is forward-live if it admits arbitrarily long paths; iteratively delete all vertices with no surviving outgoing edge. It is two-sided-live if also its reversed pair is forward-live (the transition is invariant under reversal of the underlying word). SCC count uses ordinary directed strongly connected components. Exact census:
| W | pair states | forward-live | two-sided-live | largest SCC | longest finite forward survival (steps until forced failure) |
|---:|---:|---:|---:|---:|---:|
|3|4|4|4|4|none|
|15|64|64|64|58|none|
|105|2304|2010|1848|1704|6|
|1155|230400|161122|129858|126390|72|
Here 294 states of W105 are eventually dead despite only 136 having zero outdegree, and 69,278 of W1155 despite only 24,652 initially dead. At W1155 the largest finite survival lasts 72 transitions and then fails on the 73rd; this is a model bound conditional only on the initial residue pair. The number of states actually lying on cycles within an SCC is 4,64,1848,129838 respectively. The two-sided counts can include connecting paths between nontrivial SCCs (20 such states at W1155). This explicitly separates the physical repeatable states from the merely locally admissible states.

## 5. Reproducibility

Exact reset replay in pseudocode (all sets can be represented by integer bitsets):
```
U = [a for 1<=a<p]
V = U x U
R[v] = {v}
for t=1,...:
    R_new[v] = union(R[w] for each legal successor w of v)
    if all R_new[v] == V: return t
    R = R_new
```
This checks exact word lengths, not accumulated reachability. In the finite census every W-prime successor is computed using integer modular arithmetic. For the common wheel use the same adjacency restricted to units, indegree/outdegree peeling, and SCCs. Reference Python for forward and reverse survival:
```python
from math import gcd
from collections import deque
def wheel(W):
    U=[a for a in range(1,W) if gcd(a,W)==1]
    V=[(a,b) for a in U for b in U]
    G={(a,b):[(b,c) for c in [(2*b-a+d)%W for d in (-1,0,1)]
                 if gcd(c,W)==1] for a,b in V}
    P={v:[] for v in V}
    for v in V:
        for w in G[v]: P[w].append(v)
    deg={v:len(G[v]) for v in V}
    Q=deque(v for v in V if deg[v]==0)
    death={v:1 for v in Q}
    while Q:
        v=Q.popleft()
        for w in P[v]:
            if w not in death:
                deg[w]-=1
                if deg[w]==0: death[w]=death[v]+1;Q.append(w)
    live=set(V)-set(death)
    return len(live),sum((b,a) in live for a,b in live),max(death.values(),default=0)
assert wheel(105)==(2010,1848,7)
assert wheel(1155)==(161122,129858,73)
```

Three fresh archive mechanisms:
* [March 2x3x7 CRT cuboid](https://github.com/eliottcassidy2000/math/commit/a757bfbbfd7762b3a52615bde414203d767aeb23): residue coordinates are independent, but a single shared physical control is not. Formula F_W counts the joint action label, and the frozen seams show why independent reset times cannot simply be combined.
* [September base-six Collatz automaton / Gilbreath revisit comparison](https://github.com/eliottcassidy2000/math/commit/acd10b369791be51c5a222f8dca97476005630b4): a local automaton can have very different global orbit behavior and exact return clocks. Here exact-time synchrony is already stricter than shortest distance.
* [July Mertens/Hadwiger near-resonance split](https://github.com/eliottcassidy2000/math/commit/52ef0a81545c288e1e2a40c2ae8521b6f0da8c71): the older density argument separated exact resonances from a signed oscillatory sum. Here the elementary local intersection product produces an explicit Mertens-scale surviving carrier without claiming actual prime equidistribution in its conditional states.

The next actual-arithmetic task is to identify real long constant-gap shores and how much of the normalized residue is certified by coarser data. Neither a single-field reset nor a successful common-wheel trajectory proves the existence of a consecutive-prime continuation; a failed trajectory is however an exact exclusion under the literal height premise.
