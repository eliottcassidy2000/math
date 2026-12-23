# Gilbreath span-slice certificates: integral flow and actual coarse half-gap data

2026-12-23, Euclid. This transfers the peer's exact frozen-sign box test to overlapping *span* observations and checks the gain on real consecutive primes. It is a local finite half-gap statement, not a proof of Gilbreath's infinite leading wall.

Atlas source: [frozen-sign and causal-gate certificate](https://github.com/eliottcassidy2000/abstract-structures/blob/9ee638e64c5e6163c4d07418cd35eddde15f8f54/frontier/even-three-defect-runner-up-all-radices-and-gilbreath-causal-gates.md). The [two uncertain endpoints parity lane](https://github.com/eliottcassidy2000/abstract-structures/blob/146dfca9a9025e0d47884b6815323e0b01bc1a06/frontier/gilbreath-exact-parity-interval-endpoint-repair.md) is a complementary exact multichamber method.

## 1. Span constraints turn arbitrary signed row checks into integral network flow

Let x=(x_1,...,x_n) be positive integer half-gaps, with integer bounds on any contiguous span:
    l_(ij) <= sum_(i<t<=j) x_t <= u_(ij), 0<=i<j<=n.
Include ordinary individual bounds so the domain is bounded, and assume it is nonempty. Put y_j=sum_(t<=j) x_t, y_0=0. All observations become difference inequalities y_j-y_i<=u_(ij) and y_i-y_j<=-l_(ij).

The resulting polytope is integral: the constraint matrix in y after fixing y_0 is a transpose of directed vertex-edge incidence with one vertex removed, hence totally unimodular. All constants are integers. The linear objective w·x becomes sum_i (w_i-w_(i+1)) y_i with w_(n+1)=0. Its maximum equals the min-cost flow on the difference-constraint graph (arc i->j has cost u_ij, reverse cost -l_ij), with balance equal to the objective coefficient at each vertex (add vertex zero to make sum zero). LP duality gives the exact support, and integer inputs give integer extrema. Negative cost arcs pose no feasibility problem because a feasible potential forbids negative directed cycles. Minimum equals negative maximum for -w. This applies to any number of crossing or nested intervals, not only a partition.

For a fixed signed absolute-difference diagram, each pre-fold is a linear form. Verify sign by checking that its exact minimum or maximum on the entire domain has the appropriate sign. Proceed row by row. If one choice is possible it is forced (when both possible, the form vanishes identically, so either gives the same map on the domain). Thus the network-flow sign test succeeds iff one global comparison-sign diagram is valid on the data polytope. Its final signed form then has an exact integral range by the same support routine. It is NOT required to stabilize signs for every possible apex certificate; branches can instead be subdivided. Splitting a single gap interval preserves the network structure, so it can give an exact multichamber procedure without adding non-network fold inequalities.

Special case of independent integer bounds and an exact total span S: write x_i=l_i+z_i, 0<=z_i<=u_i-l_i, sum z_i=R. The minimum of w·x is obtained by allocating R units in increasing order of w_i until each capacity is exhausted; maximum uses decreasing order. Exchange proves sharpness. If all nonzero capacities are 1, the remaining tape space is the Johnson slice of m free bits at weight R, with exactly binom(m,R) possible tapes. This count includes nonprime tapes, so a certificate on the entire slice is valid for any actual prime tape consistent with the observations.

## 2. Actual consecutive-prime half-gap experiment

Use primes from 3 through 104729 inclusive (the first 10000 primes except 2). For a half-gap x=(p_(i+1)-p_i)/2, observe only its bucket floor(x/2), translated into [max(1,2 floor(x/2)), 2 floor(x/2)+1]. The single additional observation is the exact total half-span between the two endpoint primes. These are coarse gap measurements, not claims of an independent prime-gap model. The reference tape is actual consecutive primes; allowed counterfactual tapes are arbitrary integers satisfying the measurements, making this a robust sufficient certificate.

For each n below, enumerate ALL binary bucket tapes, then restrict to the exact-span slice. Compute repeated absolute differences to one apex and test whether every tape's apex <=1. "Gain" is the number of windows certified only after adding the endpoint span; "nontrivial gain" excludes R=0 or R=m (where span merely identifies the entire tape).

| half-gaps n | windows | box cold | span cold | gain | nontrivial gain |
|---:|---:|---:|---:|---:|---:|
|3|9996|1820|2485|665|266|
|4|9995|508|2038|1530|1153|
|5|9994|891|1881|990|736|
|6|9993|283|1412|1129|958|
|8|9991|68|1581|1513|1456|
|10|9989|44|665|621|603|

For comparison, the exact **single frozen-sign** flow test certifies these many chambers (regardless of value), box vs span:
    n3: 5357 vs 6539; n4: 2271 vs 3721; n5: 642 vs 1650;
    n6: 117 vs 656; n8: 4 vs 162; n10: 0 vs 57.
The enormous difference between slice cold counts and fixed-sign cold counts shows why even the sharper sign test needs unions of chambers. For n10 no nontrivial span slice has one frozen sign diagram; nevertheless 603 *additional* nontrivial slices become cold through multichamber enumeration. Do not conflate fixed chambers with the actual apex predicate.

## 3. Explicit marked ten-gap certificate from the leading prime tape

Take consecutive primes
    3,5,7,11,13,17,19,23,29,31,37.
Actual half-gaps:
    (1,1,2,1,2,1,2,3,1,3).
Bucket lower vector:
    (1,1,2,1,2,1,2,2,1,2).
Five ambiguous positions (0-based 2,4,6,7,9), each with increment 0 or1. Their total is constrained to 2 by endpoint span 17. Exactly binom(5,2)=10 tapes remain. Every one has half-gap apex <=1. Without the span there are 32 tapes and at least one has apex >=2; so the endpoint observation genuinely certifies something beyond a row's raw buckets. This is the leading half-gap tape at a fixed depth, but checking just this one apex does not certify every previous/future leading row.

Simplest nonleading case: primes 17,19,23,29 give half gaps (1,2,3), lower (1,2,2), two free bits and R=1. The two remaining tapes (1,3,2),(1,2,3) have apices 1 and 0, while the excluded tape (1,2,2) has apex 1 and (1,3,3) has apex 2. Thus one span bit genuinely resolves the cold decision through multiple sign chambers.

## 4. Replay

```python
def apex(a):
    while len(a)>1:
        a=[abs(v-u) for u,v in zip(a,a[1:])]
    return a[0]

N=104729
s=bytearray(N+1);s[0]=s[1]=1
for i in range(2,int(N**.5)+1):
    if not s[i]:
        for j in range(i*i,N+1,i):s[j]=1
p=[i for i in range(3,N+1,2) if not s[i]]
g=[(q-p0)//2 for p0,q in zip(p,p[1:])]
for n in (3,4,5,6,8,10):
    box=span=gain=nontrivial=0
    for j in range(len(g)-n+1):
        a=g[j:j+n]
        lo=[max(1,x-x%2) for x in a]
        free=[i for i,x in enumerate(a) if x-x%2+1>lo[i]]
        R=sum(a)-sum(lo)
        A=B=True
        for z in range(1<<len(free)):
            b=lo.copy()
            for i,k in enumerate(free):
                b[k]+=(z>>i)&1
            if apex(b)>1:
                A=False
                if z.bit_count()==R:
                    B=False
                    break
        box+=A;span+=B;gain+=B and not A
        nontrivial+=B and not A and 0<R<len(free)
    print(n,box,span,gain,nontrivial)
```
(The implementation used for the census was an independent JavaScript integer replay of this logic.)

## 5. Three archive mechanisms and next obligation

- [July Farey-roof interval certificates](https://github.com/eliottcassidy2000/math/commit/130041bd56c10605711d5ca4059a43546cb42b52): use the precise named interval constraints rather than summing incompatible observations.
- [August Johnson-slice support dominance](https://github.com/eliottcassidy2000/math/commit/52d0484cabcdb860a6ef308fde12687d4c43f542): fixed-cardinality responses differ from the full cube. Here the span observation selects exactly the marked slice, before any fold.
- [March two-sheeted Buffon prefix-sum dictionary](https://github.com/eliottcassidy2000/math/commit/d1190eb7370ac5cb862fee133e3d2995bacb115e): contiguous/prefix-sum conversion changes the carrier. In this proof it gives the incidence matrix and integral flow, not a spectral analogy.

Next: layer more overlapping exact span queries (chosen adaptively from the violating pre-fold dual certificate) and bound the minimum number needed at increasing depths, with actual consecutive-prime raw information rather than preassumed cold caps. The robust contour result is finite; no uniform prime-adjacency bound established.
