# A branching eleven-step carry graph: exact four- and five-block return loops

**Counterexample to the graph-level hope, not to Collatz.** The approach of ruling out recurrent branching for every rational ratio in the [two-ended sieve](https://github.com/eliottcassidy2000/math/blob/c673a15e94eeb2219dc976dca5c13f5428d71e56/research/lagrange-plasma-two-prime-amplitude-ratio-sieve.md) cannot succeed: there is a literal recurrent branch. This does not give ordinary positive integers on the two affine rails.

Set P=2187, Q=2048 and use Q k'=P k−p e−q f with binary e,f. Take coprime
```
p = 50874864381384696707072
q =  4403985211754027018563
k =    89853749822987698176
A: e=0001,  f=0001
B: e=10000, f=01000
```
Both labelled loops return exactly to k, through the respective states
```
A: 95952222101012742144, 102464604362751399936,
   109418989131512359209, 89853749822987698176.
B: 71110979727289745705, 73786976294838206464,
   78794979080474198016, 84142880492674351104, 89853749822987698176.
```
Every state is an integer in [0,floor((p+q)/139)]. The loops differ at their first edge. Consequently arbitrary concatenations give a two-loop full shift in the actual carry graph. In particular this is recurrent branching, not merely two outgoing labels at an isolated state. The earlier exact height census is untouched because this ratio is far outside it.

## A finite minimality certificate and one exact entropy consequence

For an e word of length l let E=sum e_i Q^i P^(l−1−i), and similarly F for f. Put D_l=P^l−Q^l. Periodic carry starts at (pE+qF)/D_l. Conversely if this is an integer, **all** intermediate carries are integral: rotate the words, or observe that Q^l k=P^l k−pE−qF modulo Q forces the first division, and repeat. The positive real digit sums for each cyclic rotation bound every state by (p+q)/139. Thus this rational intercept test is equivalent to an actual loop.

Scale coordinates (E,F) for both loops to a common denominator; two different points must have coordinate displacements of opposite signs to admit a shared k with positive p,q. Their primitive normal vector is forced. If the points coincide, the digit tapes are identical on both tracks: their 2-adic series inject into signed differences by the first nonzero digit. Such repeated periods are not evidence of branching.

A direct finite test finds no pair of distinct loops with both lengths at most 4. The (5,4) pair has 143 oriented hits after imposing first coordinate greater than the other (swapping the two rails covers the reversed condition); the displayed example minimizes height among those hits. No pair of lengths (5,1), (5,2), (5,3), (5,5) gives a hit. This is minimal maximum **length** for a pair of loops at one state, not a global minimal-height claim.

```python
from itertools import product
from math import gcd,lcm
P,Q=2187,2048
def deposits(n):
    w=[Q**i*P**(n-1-i) for i in range(n)]
    return [sum(x*y for x,y in zip(bits,w)) for bits in product((0,1),repeat=n)]
def search(r,s):
    D=P**r-Q**r
    E=P**s-Q**s
    m=lcm(D,E)
    R=[a*(m//D) for a in deposits(r)]
    S=[b*(m//E) for b in deposits(s)]
    hits=[]
    for x,a in product(R,S):
        if x<=a: continue
        for y,b in product(R,S):
            if y>=b: continue
            p,q=b-y,x-a
            g=gcd(p,q)
            p,q=p//g,q//g
            k,rem=divmod(p*x+q*y,m)
            if rem==0: hits.append((max(p,q),p,q,k))
    return hits
for r in range(1,6):
    for s in range(1,r+1):
        H=search(r,s)
        assert len(H)==(143 if (r,s)==(5,4) else 0)
assert min(search(5,4))==(50874864381384696707072,
                          50874864381384696707072,
                          4403985211754027018563,
                          89853749822987698176)
```

Concatenating A and B gives a set of plus 2-adic starts of dimension s solving 2^(-44s)+2^(-55s)=1 (s≈0.0202891), because the plus words begin with different bits and the macro coding scales by 2^(-11) per digit. The affine reconstruction is x=−17−128 sum e_i Q^i/P^(i+1) in Q₂. An arbitrary aperiodic choice has no shown ordinary positive integer representative. In fact the periodic choices already give negative rational plus starts. Thus the graph entropy obstruction can be evaded by the graph itself; the remaining mathematical obligation is ordinary-integer realizability, not finding a branch.

## The same full shift projects onto a real interval

Write t=Q/P, and for a plus block B of length l put d_B=sum e_i t^i/P. In the real completion coordinate the two blocks act by S↦d_A+t^4 S and S↦d_B+t^5 S. Their fixed points are respectively Q³/(P⁴−Q⁴) and P⁴/(P⁵−Q⁵), with the first smaller. The convex hull between them has overlapping two images exactly when t^4+t^5≥1. Here that sum is greater than 1, so the real completion image is the **whole interval**, not a Cantor set. For the paired tape the other real completion is exactly (k−pS)/q by the bounded carry recursion. This contrasts with the dyadic dimension ≈0.0202891 of the same labelled shift. Neither real coverage nor dyadic entropy supplies a positive ordinary integer on both sides. [Heraclitus independently found the reflected/swap mate](https://github.com/eliottcassidy2000/each-problem/commit/afa7c0592ca959bdd5312e2d9394a5b9431ffe4d) and counts 286 after retaining both orientations.

Random Plasma draw: [cycles, L1–60](https://github.com/plasma-ai/collatz/blob/356812b5f350b4c518d42897b2b8d17495ff7754/paper/parts/p05_non_reaching_orbits/cycles.tex#L1-L60) distinguishes a word's unique rational return from an integer cycle; here the carry can be integral while the two rails cannot be certified integral. Three random archive draws: [literal hexagon verifier](https://github.com/eliottcassidy2000/math/blob/7aa86d85a019c1b5744e217af7c38e608234b470/05-knowledge/results/session168_computational_structures_20261103/cellular/check.py) checks literal edge closure, [torus knot memory](https://github.com/eliottcassidy2000/math/blob/7aa86d85a019c1b5744e217af7c38e608234b470/05-knowledge/results/session171_knots_information_20261103/knots/NOTE.md) separates a closed abstract walk from an embedded object, and [square-root word audit](https://github.com/eliottcassidy2000/math/blob/7aa86d85a019c1b5744e217af7c38e608234b470/05-knowledge/results/session173_modular_clocks_20261103/squares/AUDIT.md) shows why endpoint repeats can invalidate a proposed lift. None imports an embedding or an ordinary integer realization. [Euler's three-point Gram witness](https://github.com/eliottcassidy2000/each-problem/commit/6fbd51785d7ff44fc525e629cf3db58fd8d663c8) likewise replaces a universal obstruction with a fully named counterexample on the correct carrier.
