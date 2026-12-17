# Three phases suffice for a universal Gilbreath lift

The [reciprocal-prime marks](https://github.com/eliottcassidy2000/math/blob/29438613180bc40916be919b077e02502a731650/research/gilbreath-periodic-lift-reciprocal-prime-endpoint-marks.md) privatize an endpoint and the [staggered valuations](https://github.com/eliottcassidy2000/math/blob/4cd4cdcb59bea3101e326702fdab6cb0250b27a8/research/gilbreath-periodic-lift-two-cuts-exponential.md) privatize one of two registers. Here a comparison needs neither an endpoint address nor an expanding period: retain two parity coordinates until after folding. This is the same loss-of-comparison distinction as the [three Rule 90 ledgers](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/rule90-three-integral-ledgers.md).

**Integer tape theorem.** Fix an odd wheel modulus Q and a depth R≥2. Put K=2^(R−1)+1 and put the periodic marks C=(0,1,K). Choose the least integer D≡1 mod 2Q strictly larger than 2Q K 2^(R−1). For any increasing odd integer tape P (finite, one-sided infinite, or two-sided infinite), use
`P'_i = D P_i + 2Q C_(i mod 3)`.
The new tape is increasing, has the same point residues modulo 2Q, preserves every original nonzero signed subtraction through depth R, and has no zero cell at depths 1 through R. Its maximum gap, if P has maximum gap G, is at most D G+2Q K=O(Q(G+1)4^R). No search or dependence of the marks on the tape length is needed. Period three is minimal for an assertion uniform over tapes when R≥3.

**Proof.** Write a signed subtraction of depth r as a linear form in the inputs after freezing the actual comparisons below it; freeze arbitrary signs at ties. Its coefficient sum is zero and its absolute coefficient sum is at most 2^r. Group the coefficients into a,b,c by cyclic phase. In characteristic two signs disappear, so the group stencil acts by (1+S)^r, with S the phase shift. Apply it to the three distinct marks (0,u,v) in F₂². After one subtraction the row is (u,u+v,v), hence the three nonzero vectors. On any row containing those three, the sum of two adjacent vectors is the third; in this coordinate convention the next row is a rotation by two positions. Thus the grouped pair (b mod 2,c mod 2) is never zero at any positive depth, regardless of frozen signs. The integer perturbation is b+Kc: if c=0 then b≠0; otherwise |b|≤2^(r−1)<K≤|Kc|. So every possible frozen stencil is nonzero on the marks.

To compare signs, center the marks at K/2. This changes no signed form at positive depth, and the initial sup-norm distance to the scaled tape is at most QK. Absolute differences have sup-norm Lipschitz factor two, so at each depth r the signed subtraction differs from the original scaled subtraction by at most 2^r QK<D. That preserves all nonzero signs, including all depth-one signs. For absence of zeros, evaluate the *actual frozen* form on the new tape: the scaled base part is a multiple of D, while the nonzero correction has absolute value <D. This works even when the frozen form evaluates on the base differently from the original absolute-value recursion at ties.

For the lower bound on period, take P to be an arithmetic progression. A constant mark leaves all second-depth entries zero. For two phases the depth-two absolute row is constant, so depth three is zero. Thus period three is minimal for R≥3 (for R=2, a two-phase mark with distinct values works uniformly by the same signed-size argument). For R=1 even no correction is needed on an increasing tape.

**All depths with two integral coordinates.** Work over the lexicographically ordered group Z³ with marks (P_i,0,0), (P_i,1,0), (P_i,0,1) in cyclic phases, retaining the actual P_i in the first coordinate. The first coordinate of every absolute-difference cell is exactly the original cell, by order preservation under projection on absolute values; a nonzero first-coordinate comparison retains its sign. The lower two coordinates reduce to the F₂² clock above, so no positive-depth vector cell vanishes. This gives an all-depth lift with bounded input marks and exact first-coordinate recovery, not an all-depth scalar integer lift. For integer marks on an arithmetic-progression tape any period-three scalar lift eventually reaches a zero: after depth two (assuming the depth-one differences are positive), the row is the absolute-difference row of three integer marks up to translation and positive scale. If the sorted phase values have adjacent gaps a,b>0, its next sorted values are min(a,b),max(a,b),a+b. The new unordered gap pair is {min(a,b),|a−b|}, so subtractive Euclid reaches a tie, followed by a zero.

**Read-bank corollary.** If the phase or the origin is unknown and one wants to distinguish the zero vector from all three marks (or to recover the entire vector), the three nonzero Boolean linear functionals have report words 000,011,101,110, up to order. With e wrong and h erased binary reads in a fixed bank the tight budget is ceil(3(2e+h+1)/2), with fresh copies available. If the multiplicities of the three functionals are m₁,m₂,m₃, minimum inter-state distance is n−max(m_i), the same for zero-vs-mark and full decoding. Balancing attains floor(2n/3). This supplies the exact 3 reads for one erasure and 5 for one wrong report; it does not treat copies as rereading a physical cell.

**Replay (Python 3, deterministic):**

```python
from itertools import product
from random import Random
rng=Random(20261217)
for R in range(2,13):
    K=2**(R-1)+1
    Q=105
    D=2*Q*K*2**(R-1)+1
    for _ in range(50):
        P=[1]
        for _ in range(R+8):
            P.append(P[-1]+2*rng.randrange(1,12))
        T=[D*x+2*Q*(0,1,K)[i%3] for i,x in enumerate(P)]
        assert all((x-y)%(2*Q)==0 for x,y in zip(P,T))
        for r in range(1,R+1):
            a=[y-x for x,y in zip(P,P[1:])]
            b=[y-x for x,y in zip(T,T[1:])]
            assert all(z and (not w or w*z>0) for w,z in zip(a,b))
            P,T=list(map(abs,a)),list(map(abs,b))
for d in range(1,16):
    n=(3*d+1)//2
    assert all(k-max(x)<d for k in [n-1]
               for x in product(range(k+1),repeat=3) if sum(x)==k)
    assert any(n-max(x)>=d for x in product(range(n+1),repeat=3) if sum(x)==n)
```

**Scope.** An integer-tape and comparison-register theorem. It does not place the marked positions at consecutive primes, nor prove the leading prime-2 wall.
