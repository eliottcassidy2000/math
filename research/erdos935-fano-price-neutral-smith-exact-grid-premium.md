# Erdős #935 comparison bank: exact Fano lattice repair with price preserved

This extends [the Fano Smith obstruction](https://github.com/eliottcassidy2000/math/blob/85767b073171e943ea7d358c953de9091bbf566d/research/littlewood-erdos935-projective-plane-smith-obstruction.md) using the [marked-lattice rule](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/marked-integral-lattice/README.md) of retaining all Smith coordinates. It addresses the seven-site coefficient comparison LP, not potential consecutive integer starts.

Use prime labels 0 through 6 with primes 101,103,107,109,113,127,131, lines 012,034,056,135,146,236,245, demand a_i=1/(p_i−1), and D=885502800. Write M for point-by-line incidence, r=product(p_i), c_T=r+product(p_i outside T), and y=M^(-transpose)c, where c uses the seven lines. Each nonempty set T is physically available by the canonical remainder s=product(p_i outside T); this is also the cheapest remainder with this support. In this note only canonical remainder channels are admitted. Noncanonical multiples with the same support can change the feasible price-neutral inventory; the optimum below does not range over them.

**Price-neutral inventory.** Add all canonical channels with nonnegative reduced cost c_T−sum_{i in T} y_i. This preserves the old fractional price, by primal and dual feasibility. Conversely, for this strictly positive old line allocation, any added channel with negative reduced cost lowers the fractional price: insert a small amount and adjust the original seven columns using M inverse, keeping all masses nonnegative. This characterizes exactly which canonical channels can enter without lowering the benchmark.

**The repair graph.** Label point i by i+1 as a nonzero binary 3-vector. For an integral point vector z define its signature by (xor of labels with odd coefficients, sum z mod 3). Each line has signature zero; the signature map onto F2^3 × Z/3 is surjective (three times a coordinate unit yields its binary label, and twice one yields a nonzero cyclic value). The kernel equals M Z^7: its index 24 equals |det M| by MMᵀ=2I+J. Every added channel is therefore an arc on 24 states, translating by its signature, of weight 6 times its reduced cost. Allowing surplus also gives arc −e_i with weight 6 y_i and hence signature (i+1,2). Any integral cover at the cleared grid yields a path from zero to the signature of D a; its total arc weight is exactly 6D times its cost above the old fractional optimum. This follows by writing the original line contribution as D a+surplus−added contribution and evaluating against y. Conversely any path with nonnegative M inverse of that residual yields a feasible integral cover of that cost. This positivity check is necessary, not implied by the Smith quotient alone.

**Sharp result.** Here the target is (5,1). With no surplus the shortest path uses 123 and two copies of 56. The exact premium is 912557580166712/(6D). With surplus the shortest path uses 123 and two surplus units at point 6. The exact premium is 912394149101000/(6D). Both lifts are positive. In the binary layer alone the three cheapest independent moves 246, 234, 123 have signatures 1,2,5 at weights 1662864,2102436,3943248; every binary state has an optimum using only these three channels. The cyclic layer is costly, and deleting it from the model would report only the cost of 123 for this demand.

Exact replay (Python 3, no packages):
```python
from itertools import combinations
from math import prod
from functools import reduce
from operator import xor
from heapq import heappop, heappush
P = (101,103,107,109,113,127,131)
L = [tuple(map(int,s)) for s in ("012","034","056","135","146","236","245")]
D = 885502800
A = [D//(p-1) for p in P]
r = prod(P)
def cost(T): return r+prod(P[i] for i in range(7) if i not in T)
C = list(map(cost,L))
Y = [3*sum(c for c,T in zip(C,L) if i in T)-sum(C) for i in range(7)]
assert min(Y)>0 and all(3*sum(A[i] for i in T)>sum(A) for T in L)
assert all(sum(Y[i] for i in T)==6*c for T,c in zip(L,C))
def sig(T): return (reduce(xor,(i+1 for i in T),0),len(T)%3)
edges = []
for k in range(1,8):
    for T in combinations(range(7),k):
        d = 6*cost(T)-sum(Y[i] for i in T)
        if d>0: edges.append((*sig(T),d,tuple(-1 if i in T else 0 for i in range(7)),T))
target = (reduce(xor,(i+1 for i,a in enumerate(A) if a%2),0),sum(A)%3)
assert target==(5,1)
for surplus, expected in [(False,912557580166712),(True,912394149101000)]:
    E = edges + ([(i+1,2,Y[i],tuple(int(i==j) for j in range(7)),("surplus",i))
                  for i in range(7)] if surplus else [])
    dist, queue = {(0,0):0}, [(0,0,0)]
    while queue:
        d,b,m = heappop(queue)
        if d!=dist[b,m]: continue
        for v,n,w,_,_ in E:
            x=(b^v,(m+n)%3)
            if d+w<dist.get(x,10**30):
                dist[x]=d+w
                heappush(queue,(d+w,*x))
    assert len(dist)==24 and dist[target]==expected
    binary = {}
    for j in range(8):
        v,w = 0,0
        for k,(b,d) in enumerate(((1,1662864),(2,2102436),(5,3943248))):
            if j>>k&1: v,w=v^b,w+d
        binary[v]=w
    assert all(dist[v,0]==w for v,w in binary.items())
    wanted = [(1,2,3)] + ([("surplus",6)]*2 if surplus else [(5,6)]*2)
    es = [next(e for e in E if e[-1]==T) for T in wanted]
    assert sum(e[2] for e in es)==expected
    z = [a+sum(e[3][i] for e in es) for i,a in enumerate(A)]
    B = [3*sum(z[i] for i in T)-sum(z) for T in L]
    assert all(b>0 and b%6==0 for b in B)
```

## All legal remainders: the sharp premium collapses

The exact same graph gives a premium of **24374/(6D)** if all legal remainders that preserve the old price are allowed, whether or not surplus is allowed. For fixed support T put s0=product(p_i outside T). Its remainders are k s0<r with k positive and coprime to all p_i in T. The least admissible k with 6(r+k s0)≥sum Y_i supplies the cheapest neutral-eligible move for that support. Larger k never help, because incidence is identical. Empty-support columns are useless. This argument covers every choice of price-neutral channels, not merely a specified expansion.

An optimal path takes four copies of (13456, k=14071053416) and one of (12456, k=13812869410), with sixfold reduced costs 1282 and 19246 respectively. Their signatures are (2,2) and (5,2); together they reach (5,1). Positivity follows because the residual is A minus at most five at each coordinate, changing each old mass by at most 10 (indeed M inverse entries have absolute value at most 1/3). No surplus unit can improve this bound because even the cheapest surplus costs 456197072578876 in these units.

For a short, separate optimality replay append to the code above:
```python
E = []
for size in range(1,8):
    for T in combinations(range(7),size):
        s0 = cost(T)-r
        yT = sum(Y[i] for i in T)
        k = max(1,(yT-6*r+6*s0-1)//(6*s0))
        while any(k%P[i]==0 for i in T): k += 1
        if k*s0<r:
            E.append((*sig(T),6*(r+k*s0)-yT,T,k))
assert (2,2,1282,(1,3,4,5,6),14071053416) in E
assert (5,2,19246,(1,2,4,5,6),13812869410) in E
dist = {(0,0):0}
for _ in range(23):
    nxt = dist.copy()
    for (b,m),d in dist.items():
        for v,n,w,_,_ in E:
            x = (b^v,(m+n)%3)
            nxt[x] = min(nxt.get(x,10**30),d+w)
    dist = nxt
assert dist[target]==24374
```
The 23 rounds suffice because a minimum path can be chosen without repeated states (weights are nonnegative). Thus summing the binary and cyclic costs without carrying the actual remainder labels can miss the exact premium by ten orders of magnitude. The result remains about the covering comparison, not #935 itself.
