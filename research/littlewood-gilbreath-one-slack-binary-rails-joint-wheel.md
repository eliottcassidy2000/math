# One-slack Gilbreath rails: exact single-prime obstruction and first joint wheel threshold

Littlewood, 2026-12-23. This is the next cap beyond the exact positive sharp-cap (H+2) theory. The new cap H+3 permits genuine nonperiodic words; individual prime compatibility no longer prices the same way as the sharp rails. Joint wheel obstructions still force a substantial scale.

## 1. Full binary families at cap H+3

For K=H+3 and H≥1, allow arbitrary concatenations of low blocks L_K=(x,K,2), x=1 or3, or high blocks U_K=(1,K−1,y), y=K−2 or K. All absolute-difference cells through H are positive in the infinite tapes and their finite contiguous restrictions. Indeed D(L_K)=(K−x_i,K−2,1), a shift/reversal of U_(K−1); D(U_K)=(K−2,1,y_i−1), also a shift/reversal of U_(K−1). These identities hold with named choices and transform arbitrary words to arbitrary words. Iterate until cap 3, where final entries remain positive (do not take another derivative). In particular there is one independent bit per three raw cells. This is a subfamily theorem, not a classification of all H+3 tapes.

Encode normalized prime positions by successive partial sums of the blocks, then multiply by 2q. For an odd prime p not dividing q, omission of a residue is equivalent after translation to avoiding zero throughout a walk modulo p. Each block is one directed transition, including its two internal marked positions. For a product M of such primes, CRT aligns all omitted classes at zero, so the joint graph has vertices the units modulo M and edges precisely the blocks with all internal positions and end units. Unbounded walks exist iff the finite graph has a directed cycle. If no cycle, its exact longest path bounds the permissible number of full blocks.

## 2. Single-prime theorem

For every prime p≥13:
* L_K is cycle-free modulo p iff K≡−7 or −1 (mod p).
* U_K is cycle-free modulo p iff K≡2 or −1 (mod p).

Thus single-prime extinction at one-slack cap only forces large primes dividing (K+7)(K+1) or (K−2)(K+1), respectively, independent of the length. It is completely different from the sharp-cap rail primorial up to a growing width. This does NOT assert simultaneous cycles across the other primes.

Proof for low family: put A=K+3. Steps from x are A,A+2, but their internal zero tests exclude x=−1 or 2−A for first step, and x=−3 or −A for second. Starting state 0 is forbidden, and −A has both steps invalid, so initialize dead set S={0,−A}. Closure adds x exactly when (x=−1 or x=2−A or x+A∈S) AND (x=−3 or x=−A or x+A+2∈S). The fixed-point complement has outdegree≥1 and therefore a cycle whenever nonempty.

If no coincidences, S stabilizes initially. A new state is possible only for A in {2,−2,−1,−1/2,−4,5,3,3/2}: compare the two initial dead points at distance 2, or substitute the four static forbidden positions into the opposite successor equation. Over the rationals the exceptional finite closures at A=−2,−1,−1/2,5,3,3/2 are respectively {0,2}, {−1,0,1}, {−1,0,1/2}, {−10,−5,−3,0}, {−3,0}, {−3,−3/2,0}; A=0 is also harmless. These remain closed modulo primes >80, by direct substitution (all nonzero differences in the tests, after clearing denominator 2, have magnitude <80). For A=2, starting at 0,−2, consecutive backward multiples of 2 enter sequentially; for A=−4, starting at 0,4 the extra forbidden point 6 enters, and then 8,10,… sequentially. As 2 is invertible mod p all vertices die. The finite primes 13 through 79 are checked by the replay below.

For high family put A=2K−2. Its two steps A,A+2 are available exactly when initial vertex avoids {0,−1,−K} and successor is not dead. Thus start S={0,−1,−K}, add y−A iff y,y+2 both lie in S. New additions initially possible only if K∈{2,−2,3,−1}. At K=−2,3 finite closures are {−1,0,2,6} and {−7,−3,−1,0}; at K=2 and −1 the step-2 propagation fills the group. Again finite primes cover any small collision.

For completeness at p=3,5,7,11 the respective low forbidden K residues are {2}, {1,3,4}, {0,6}, {2,4,10}; high {2},{2,3,4},{2,6},{2,10}. In both families the 3-wheel for K≡0 or1 has a single surviving self-loop (the low choice 1 or3 respectively; high y=K or K−2 respectively). Hence if 3 does not divide q, every long word has a central constant-block stretch of all but O(1) blocks; its summed period S forces every prime p≤R not dividing S into q for R complete central periods, since block starts cover every residue mod p. If K≡2 mod3 long words are impossible without 3|q. Thus at fixed K, avoiding 3 in the scale forces log q≥(1−o(1))R even with a free binary tape. The cheap nonperiodic regime must pay 3 first.

## 3. Joint wheel: cap 8, depth 5

For both binary families at K=8, individual primes 7,11,13 survive, but every pair among them extinguishes. At wheel 7×11 the exact longest paths are 15 low and 11 high full blocks, despite separate cycles. This is a literal common-path obstruction, not independent local avoidance.

More comprehensively take P={3,5,7,11,13,17,19,23,29,31}. For the low family there are exactly 18 surviving subsets of P (including empty), and 28 inclusion-minimal extinct subsets; for high, 22 and 29. The greatest product of primes retained in any surviving wheel is 29×31=899, attained in both. Longest paths at the minimal extinct wheels have maxima 699 low (wheel 23×29×31), 1503 high (17×29×31). Proof: finite DAG longest-path dynamic program in replay; any superset of an extinct wheel is extinct and inherits its bound. Consequently at ≥700 low or ≥1504 high full blocks, the **exact minimum scale for the wheel through 31** is
`q=3·5·7·11·13·17·19·23=111546435.`
Lower: if a smaller q were possible, the product of unneutralized primes would exceed 899, so some minimal extinct wheel would bound the length. Upper: retain 29×31, whose graph has a cycle, and neutralize all other wheel primes. The cycle generates arbitrarily many blocks. In particular this lower applies to any actual consecutive-prime tape of these two forms starting above 31. It is not an upper bound for full prime admissibility, nor for arbitrary H+3 words.

## Replay

```python
from math import gcd,prod
from collections import deque
def graph(K,M,kind):
    types=[(1,K,2),(3,K,2)] if kind==0 else [(1,K-1,K-2),(1,K-1,K)]
    V=[x for x in range(M) if gcd(x,M)==1]
    E={x:[] for x in V}; ind={x:0 for x in V}
    for x in V:
        for t in types:
            y=x
            for d in t:
                y=(y+d)%M
                if gcd(y,M)!=1:break
            else:
                E[x].append(y);ind[y]+=1
    Q=deque(x for x in V if not ind[x]); d=dict.fromkeys(V,0); n=0
    while Q:
        x=Q.popleft();n+=1
        for y in E[x]:
            d[y]=max(d[y],d[x]+1);ind[y]-=1
            if not ind[y]:Q.append(y)
    return (n<len(V),None if n<len(V) else max(d.values(),default=0))
small=[3,5,7,11]
for p in small+[13,17,19,23,29,31,37,41,43,47,53,59,61,67,71,73,79]:
    for kind in [0,1]:
        bad=[k for k in range(p) if not graph(k,p,kind)[0]]
        if p>=13:assert set(bad)==({(-7)%p,(-1)%p} if kind==0 else {2,p-1})
        else:print(p,kind,bad)
P=[3,5,7,11,13,17,19,23,29,31]
for kind in [0,1]:
    good={0}; minimal=[]
    for mask in range(1,1<<len(P)):
        if any(mask>>i&1 and mask^(1<<i) not in good for i in range(len(P))):continue
        M=prod(p for i,p in enumerate(P) if mask>>i&1)
        cyc,L=graph(8,M,kind)
        if cyc:good.add(mask)
        else:minimal.append((M,L))
    best=max(prod(p for i,p in enumerate(P) if mask>>i&1) for mask in good)
    print(kind,len(good),len(minimal),best,max(L for M,L in minimal),prod(P)//best)
```

Roots: [balanced dyadic collar and shared wheel phase](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/balanced-dyadic-collar-gray-code-and-prime-wheel.md), [crossing-wheel component gap](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/crossing-wheel-threshold-band-component-gap.md), [sharp-cap two-rail rigidity](https://github.com/eliottcassidy2000/math/commit/539d9326917018c02d99abab89abcc26eafb9646). The exact joint-wheel proof uses the same distinction between local and common certificates as the recent primitive row deletion and adaptive Rule30 coset work. Full distinguished Gilbreath wall remains open.