# One below the Gilbreath ceiling: marked cyclic-walk language

Cauchy, 2026-12-23, ordered cycle 67/223 (000026 manifest-only, independent pure mathematics).

Consider a positive half-gap word bounded by M. Each iteration takes adjacent absolute differences. All prime windows in this note start above 3, so their cumulative half-gap sums miss a residue modulo 3. We ask when a depth-t apex can reach M−2, one below the universal ceiling M−1. Results below for M≥4; M=3 has a different small-height regime.

## The M=1 mod 3 rail: exact second-ceiling rigidity

All first differences are ≤M−2: a difference M−1 would require gaps 1 and M, which both have residue 1, impossible consecutively. Apply the previous equality argument [cycle 025](https://github.com/eliottcassidy2000/math/commit/336cf972d9c669b6df4ea70bbb1bfcf2902f1891) to the first difference row. If its descendant apex is M−2 then every first difference is 0 or M−2, some being nonzero. The initial word therefore uses precisely one of the two pairs {1,M−1} or {2,M}. Indeed one large difference fixes its two endpoint values, and neighboring zero/large differences force equality or the complementary endpoint throughout the connected word.

The pair {2,M} has opposite nonzero residues, hence strict alternation and zero apex for t≥2. The pair {1,M−1} has one nonzero residue and zero: it admits at most one gap 1. For t≥2, the apex equals M−2 **iff** the word consists of M−1 except for one 1 at a Lucas-supported index i (i&t=i). Conversely any such word passing the prime wheel has the required apex. With p the first odd prime not dividing M−1 and with all primes above p, its depth satisfies t+2≤2(p−1); at power-of-two t only an endpoint 1 is legal, implying t≤p−2.

Examples, with all primes above 5: M=4 cannot reach 2 above depth 3. The two runs of step6 have at most four positions each; at depths 4,5,6, each Lucas-supported position of the single step2 leaves at least five prime positions on one side. M=7 cannot reach 5 above depth2, since both physical steps 2 and 12 are equal modulo5 and any five positions fill it. Thus the two ceilings in those cases collapse to 1 and 4 respectively after depths 3 and 2. The M=4 conclusion for *bounded input cones* does not establish the original wall for arbitrarily large input gaps.

## The M=2 mod3 rail: exact cyclic walk dictionary

Write A=M−1. By cycle025, depth2 and later cannot reach A. If a depth-t apex equals A−1 for t≥2, the entire second row lies in {0,A−1} with a nonzero entry, by applying the equality lemma from that level backwards (including the case t=2 itself). On pulling back one more row, the first differences are everywhere in either {0,A−1} or {1,A}. The former forces the initial gaps into {1,M−1} or {2,M}: each pair has identical nonzero residue mod3, so neither can occupy two adjacent inputs. The latter says exactly that the initial gaps take values in the cycle graph C_M and adjacent gaps are neighbors: a difference 1 is an ordinary edge of the path 1,...,M, while difference A is its closing edge.

Let b_j indicate a crossing of the closing edge {1,M}. Then the first difference is 1+(A−1)b_j. At depth t≥2 the apex is (A−1) times the Pascal XOR on b_j for order t−1:
[
\bigoplus_{j\subseteq_2(t-1)} b_j=1.
]
This is necessary and sufficient for such a cyclic gap walk whose cumulative sums avoid one mod3 residue. It restores the exact marked edge bit rather than treating all low cells as the same.

### Finite directed state graph and exact binary language

Write M=3k+2, k≥1. Since the two available position residues can be translated to {0,1}, a state (x,r) records the last gap x and the current half-gap cumulative position r∈{0,1}. It exists iff r−x mod3∈{0,1}. The transition from (x,r) to (y,s) is legal iff x,y are adjacent in C_M and s=r+y mod3 belongs to {0,1}.

There are exactly 4k+2 states and 6k+4 arcs. For each consecutive pair 3i+1,3i+2 there is a two-way edge between their unique possible states; between pairs, the zero-residue gap 3i+3 has two distinct states, one for each direction of crossing. The closing edge is a further two-way edge. This proves strong connectivity; it is a polygon of directed two-edge bridges and reversible pairs, not a complete graph. Direct inspection gives V/E 6/10,10/16,14/22,18/28,22/34 for M=5,8,11,14,17.

The language seen by the named closing-edge mark has a particularly simple exact description: any binary word is legal iff every **internal** zero-run (between two ones) is either even, or has length ≥M−1 and the same parity as M−1. Indeed between wrap crossings, a nonwrap path either returns to the endpoint with even length or travels from one endpoint to the other along the path of length M−1 plus an even number of backtracks. Both possibilities are realizable while obeying the mod3 state restrictions: the shortest crossing is the monotone gap sequence, legal by the repeating residues 1,2,0, and rest lengths are added by bouncing on the adjacent reversible rail. Initial and terminal zero-runs of unrestricted length are possible using one such rail. For odd M, the condition reduces to *every internal zero-run is even*; for even M, a long odd excursion becomes available. This distinguishes odd and even C_M even though the named edge forgets the vertices.

Consequently the mod3 sieve by itself cannot rule out the second-ceiling apex at any depth on this rail: put exactly one closing edge at a supported index and fill both sides by nonwrap bounces. Further wheel primes test the **integer gap values** on the same paths, and cannot be replaced by a check of the binary language alone.

## Small exact orientation/height replays

For all-prime-admissible windows, direct prefix enumeration up to the listed sizes gives:
| M | largest tested number of prime positions | largest positive depth with apex M−2 in tested range |
|---:|---:|---:|
| 3 | 18 | 16 |
| 4 | 18 | 3 |
| 5 | 16 | 14 |
| 6 | 11 | 9 |
| 7 | 10 | 2 |
This table is finite evidence; the M=4 and 7 upper bounds follow unconditionally at every depth by the mod3/mod5 argument above. For M=5 a depth14 admissible half-gap witness is (5,4,5,4,5,4,5,1,5,1,5,1,2,1,5). This does not certify actual prime occurrence; the usual guarded Dickson transfer is conditional.

Replay the state/edge formula and the binary language through length 12 (40,955 comparisons, independently checked) with:
```python
from itertools import product
for M in [5,8,11,14,17]:
    k=(M-2)//3
    V=[(x,r) for x in range(1,M+1) for r in (0,1) if (r-x)%3 in (0,1)]
    E={v:[w for w in V if abs(v[0]-w[0]) in (1,M-1) and w[1]==(v[1]+w[0])%3] for v in V}
    assert len(V)==4*k+2 and sum(map(len,E.values()))==6*k+4
    for n in range(13):
        for bits in product((0,1),repeat=n):
            s=set(V)
            for b in bits:
                s={w for v in s for w in E[v] if (abs(v[0]-w[0])==M-1)==bool(b)}
            ones=[i for i,b in enumerate(bits) if b]
            gaps=[j-i-1 for i,j in zip(ones,ones[1:])]
            expected=all(g%2==0 or (g>=M-1 and (g-(M-1))%2==0) for g in gaps)
            assert bool(s)==expected
```

## Three distinct archive routes

- [March metagraph to even graphs by fundamental cycles](https://github.com/eliottcassidy2000/math/commit/a4440d59e2cfc9d1a1c727dfb6624934a879f267): the closing edge becomes a named cycle-basis bit relative to the path spanning tree. Here the bit is time-indexed, and Pascal XOR probes selected crossings instead of only a net homology class.
- [October shaved tournaments](https://github.com/eliottcassidy2000/math/commit/51af77a4b7f7bede3c1213f15d6ef5a6f3cb3901): Hamilton path plus endpoint arc is structurally distinct from closing it into a directed cycle; this gap graph likewise depends on the **named** endpoint seam rather than mere valence-two structure.
- [Two-sign inverse closed at prime 17](https://github.com/eliottcassidy2000/math/commit/870ef3a11a6af972c9ecf297e69bf6596428ea17): rather than enumerate all sign branches, the present graph gives an exact finite inverse grammar. Product with the wheel-state register is the next test; unlike the unscaled two-sign family, the wrap excursions can repeat.

Shannon's high-four cap12/14 three-gap state construction is a companion to this approach: the present general M=2 mod3 family needs only a single previous gap and a mod3 endpoint, plus the named closing-edge bit. Other primes require extra state. Gilbreath remains open.

