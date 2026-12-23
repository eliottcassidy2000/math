# The fifth-leg matching clock has a rank-six association scheme and exact torsion

2026-12-23. Extend [the 48-state harmonic proof](littlewood-binary-fifth-leg-exact-harmonic-spectrum.md) and peer Cauchy's Moore-distance comparison ([commit](https://github.com/eliottcassidy2000/math/commit/734949fbc23a55bdae629ec7b02af59647c318da)). All statements below are exact for that finite graph, not general Moore graphs.

## 1. Distance three splits into two coherent types

Let X be the cross-chart degree-7 adjacency. In order, define relation matrices R0=I, R1=X, R2 (same parity, different chart), R3 (opposite parity, same chart), R4 (opposite parity, different chart, not adjacent), R5 (distinct same parity, same chart). Their valencies are (1,7,21,3,14,2), respectively. By the explicit matching geometry and common-neighbor law,

    X² = 7I+2R2,    X R3=R2,
    R3²=3(I+R5),    X R5=R4.

Because X is invertible, all six matrices are in Q[X]. Its six distinct eigenvalues ensure this is exactly a six-dimensional algebra. The matrices partition all ordered pairs, are symmetric, and are closed under ordinary multiplication as well as Hadamard multiplication. Hence they give a commutative rank-six association scheme, not merely an equitable distance partition. Exact intersection counts verified at all 2304 ordered pairs; multiplication by X has coefficient rows (R0,...,R5) as follows:
```
0 1 0 0 0 0
7 0 2 0 0 0
0 6 0 7 6 0
0 0 1 0 0 0
0 0 4 0 0 7
0 0 0 0 1 0
```
In particular X³=19X+14R3+12R4. So the two distance-three types are distinguishable by named walk counts 14 and 12; the graph is not distance-regular although its distance-layer sizes are uniform. Its first eigenmatrix, with columns R0,...,R5, is

| X eig | multiplicity | eigenmatrix row |
|--|--|--|
| 7 | 1 | 1,7,21,3,14,2 |
| -7 | 1 | 1,-7,21,-3,-14,2 |
| 1 | 7 | 1,1,-3,-3,2,2 |
| -1 | 7 | 1,-1,-3,3,-2,2 |
| √7 |16| 1,√7,0,0,-√7,-1 |
| -√7 |16| 1,-√7,0,0,√7,-1 |

## 2. Exact mixing after conditioning on the sign shore

Uniform simple random walk along X alternates shores. For r≥0, the even-step transition on one shore equals

    (HHᵗ/49)^r =
        J24/24 + 49^(−r)(B−J24/24) + 7^(−r)(I−B),
        B=I8⊗J3/3.

For even 2r, the only positive deviation from uniform is at the initial site. For odd 2r+1 the positive deviations are precisely its seven original neighbors, since an opposite-shore target in a different chart receives exactly one edge from the initial same-sign triple and targets in its own chart receive none. Thus the exact total variation distance from uniform on the active shore is

    TV(2r)   = 2/3 · 7^(−r) + 7/24 · 49^(−r),
    TV(2r+1) = 2/3 · 7^(−r) + 1/24 · 49^(−r).

The formulas include r=0. Forgetting chart names or sign is not equivalent to mixing on the full state space: the alternating sign itself never mixes without conditioning, and the 32 hidden dimensions dominate the conditional error.

## 3. Integral critical groups before and after restoring the internal banks

Let A=X+R3+R5 be the full degree-12 adjacency. The chart quotient remains K8 for either graph's Laplacian. From the spectra the spanning tree orders are
```
tau(X)=14·6^7·8^7·42^16/48 = 2^41 3^22 7^17
tau(A)=8^7·20·12^7·162^16/48 = 2^49 3^70 5.
```
The reduced integer Laplacians have the following primary invariant factors, with trivial factors omitted (⊕ denotes direct sum):
```
K(X)_2 = (Z/2)^17 ⊕ (Z/16)^6
K(X)_3 = (Z/3)^8 ⊕ (Z/9)^7
K(X)_7 = (Z/7)^17

K(A)_2 = (Z/2)^22 ⊕ Z/8 ⊕ (Z/16)^6
K(A)_3 = Z/27 ⊕ (Z/81)^8 ⊕ (Z/243)^7
K(A)_5 = Z/5
```
Computed by unit-pivot elimination modulo p^16, then dividing the entire unpivoted residual by p whenever no unit pivot remains. Each division raises all remaining valuations by one. The valuations sum to the spectral tree orders above, verifying no other primes or hidden factors. For each p the matrix starts at rank47. Here is a reproducible exact certificate, using the same V,X,color from the prior matching proof:
```python
from collections import Counter
def samechart(a,b):return a[0]==b[0]
def lap(full):
    d=12 if full else 7
    return [[d if a==b else -int(b in X[a] or (full and samechart(a,b)))
             for b in V[:-1]] for a in V[:-1]]
def primary(M,p):
    q=p**16
    M=[[x%q for x in row] for row in M]
    e=0; val=[]
    while M:
        n=len(M)
        pivot=next(((i,j) for i in range(n) for j in range(n) if M[i][j]%p),None)
        if pivot is None:
            assert q>1 and all(x%p==0 for row in M for x in row)
            M=[[x//p for x in row] for row in M]
            q//=p;e+=1;continue
        i,j=pivot
        M[0],M[i]=M[i],M[0]
        for row in M:row[0],row[j]=row[j],row[0]
        u=pow(M[0][0],-1,q)
        M=[[(M[i][j]-M[i][0]*u*M[0][j])%q
            for j in range(1,n)] for i in range(1,n)]
        val.append(e)
    return Counter(val)
for full,primes in [(False,(2,3,7)),(True,(2,3,5))]:
    print(full,{p:primary(lap(full),p) for p in primes})
```
The chart quotient is insensitive to the internal bank operation, yet it deletes all 17 seven-primary factors, introduces a five factor and increases the three-primary height from 2 to 5. The hidden torsion is not a scalar count of states. If S is chart summation and T replication, both commute appropriately with the Laplacian of K8, and ST=6I; thus at primes not dividing 6 the chart quotient splits off canonically, but its own critical group has no such odd torsion. In particular the 7-versus-5 switch is entirely hidden on the quotient.

Crosswalks: [March Waggly association-scheme test](../04-computation/waggly_scheme_s20ft.py), [nine-clock ternary transfer](nine-clock-ternary-critical-layer-k6-transfer.md), and [December Hoffman–Singleton repair rank-12 scheme](../05-knowledge/results/shannon_hoffman_singleton_repair_rank12_association_scheme_20261212.md). The last has a larger coherent algebra than its adjacency spectrum; our 48-address chart is monogenic instead. The named Smith flag in the peer's prime-power completion theorem and this graph critical group are two separate exact ways of retaining a hidden prime-dependent register.
