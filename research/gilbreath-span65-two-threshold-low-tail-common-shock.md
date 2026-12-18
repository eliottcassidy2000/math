# Unequal low-tail thresholds reveal a shared shock for the span-65 pair

[Littlewood's equal-threshold estimate](https://github.com/eliottcassidy2000/math/blob/6689ad9bb0f79f90b3c00d8b896ced4cdf421f24/research/littlewood-gilbreath-span65-low-weight-tail-dependence.md) gives exponent 71 when both orders approach their compatible floors together. Taking unequal thresholds identifies the entire conditional limit, not just its diagonal.

Keep the same two half-offset sets A,B and pin a compatible spacing address through any fixed Y≥131. Let Z₊ and Z₋ be the nonnegative logarithms of the two singular-series weights relative to their respective pinned floors, and set U±=log(1/Z±) with the convention U=+∞ when Z=0. Take spacing density within the pinned address; write upper and lower densities if a specific threshold's density is not known to exist. As min(u,v) tends to infinity, **uniformly with no bound on u/v**,
```
P(U₊ ≥ u and U₋ ≥ v)
   ∼ K_Y(71) / [min(u,v)^21 max(u,v)^50].
```
The constant K_Y(71) is the same as in the equal-threshold theorem.

## Two different cutoffs

For p>Y there are 50 collision addresses per order, 29 shared, 71 in their union; reduction modulo p does not identify distinct addresses. A single hit has log contribution at least log(1+1/(p−16)), and all contributions are nonnegative. For a threshold e^(−u), a hit below e^u/2 is therefore forbidden for large u. This gives an upper density by CRT.

For the lower bound put R=e^min(u,v) and S=e^max(u,v). Avoid the union of 71 addresses through R, then avoid only the stricter order's 50 addresses from R to S. The exact density is
```
A₇₁(R) · A₅₀(S)/A₅₀(R),
where A_m(T)=∏_(Y<p≤T)(1−m/p).
```
For the looser order, in the intermediate band the allowed residues are uniform on the complement of the stricter order's set. A remaining hit therefore has probability O(1/(p−50))=O(1/p), and contributes O(1/p). Beyond S use the same bound without any restriction. For the stricter order, only primes beyond its own cutoff contribute. Thus the conditional expected log remainder for either order is O(1/(T log T)) at its own cutoff T. Markov removes a relative O(1/log R) of the CRT avoidance set to satisfy both thresholds.

The density statement about the intermediate band uses finite CRT only. For the infinite remainder, average first over spacings up to X for each fixed R,S. With the finite period Q fixed, each remaining hit has frequency O(1/p+Q/X); only p≤X+65 can hit when d>65. Its O(1/p) log term leaves an O((Q/X) log log X) error, which vanishes. This is the same order of limits as in the equal-threshold proof. Mertens' product gives the displayed asymptotic from the lower bound. The upper bound is identical with both cutoffs halved, which changes neither asymptotic logarithm. All relative errors can be taken in terms of the smaller cutoff.

## Conditional common-shock limit

Condition on U₊,U₋≥x and set W±=log(U±/x). For a,b≥0 the limiting survival function is
```
exp(−21a−21b−29 max(a,b)).
```
This is the law of (min(E₊,E₀), min(E₋,E₀)), where E₊,E₋,E₀ are independent exponentials of respective rates 21,21,29, a [Marshall–Olkin common-shock law](https://doi.org/10.1080/01621459.1967.10482885). The density above confirms convergence of this conditional distribution by inclusion-exclusion on upper rectangles; the two marginal limits are continuous. In particular, **29/71 of the limiting law lies on the diagonal**, since the common clock wins the exponential race with that probability. This is diagonal mass of the rescaled limiting law, not a claim that the original two real weights are exactly equal with positive density.

The pair thus exhibits negative overall covariance yet a shared rare-event component after conditioning near compatible floors. This says nothing about observed consecutive-prime runs or the leading Gilbreath column.

```js
const A=[0,2,15,18,29,32,54,65], B=[0,2,14,20,27,33,54,65];
const L=new Set(A.flatMap(a=>B.map(b=>a-b))), R=new Set([...L].map(a=>-a));
const shared=[...L].filter(a=>R.has(a)).length;
if(L.size!==50||R.size!==50||shared!==29||new Set([...L,...R]).size!==71)throw Error("address partition");
for(const a of [0,1,4])for(const b of [0,1,3])
 if(Math.abs((21*a+21*b+29*Math.max(a,b))-(21*Math.min(a,b)+50*Math.max(a,b)))>1e-10)throw Error("survival");
```

## Resolving the diagonal: five atoms on the finer scale

The logarithmic shock law hides what happens **inside** its diagonal. In the same joint rare event Z₊,Z₋≤e^(−x), the untransformed *log excess ratio* Z₊/Z₋ has the following weak limit on the extended nonnegative line:

| ratio | 0 | 1/2 | 1 | 2 | +∞ |
|---|---:|---:|---:|---:|---:|
| mass | 21/71 | 3/71 | 23/71 | 3/71 | 21/71 |

In particular a shared shock does not always make the two excesses equal even to first order. Only 23/71 of the total law lies at ratio 1; the other six shared addresses split equally between 1/2 and 2.

**Proof.** The equal-threshold proof implies that conditioning on the true joint event differs by o(1) in relative probability from conditioning on no union hit through R=e^x. In one direction, no hit through R still misses the threshold only on a relative O(1/log R) set by the tail argument. In the other direction any admitted hit is in (R/2,R]; allowing that band gives only o(1) more relative mass by Mertens. These two bounds also hold for upper spacing densities.

After the finite CRT avoidance event, let q be the first prime to hit the union. In the independent uniform residue model, q is finite almost surely because Σ_p 71/p diverges. Conditional on q, its hit address is exactly uniform on the 71 distinct addresses. Each orientation's contributions from primes after q, multiplied by q, tend to zero in probability: conditional on q and its address their scaled mean is O(1/log q), and q>R. Thus q(Z₊,Z₋) converges to the pair of integer multiplicities at a uniformly chosen address (zero for an inactive orientation), because q log(1+m/(q−16))→m. To transfer this reasoning to spacing densities, first restrict q to a fixed finite range, use CRT on the first-hit events in that range and the same spacing-tail estimate as above, then exhaust the range. The cutoff with no hit before it tends to zero by the avoidance product. The two multiplicities never vanish simultaneously, so their ratio is continuous into [0,+∞] at every limiting pair, with the usual extended-value convention. Changing from CRT conditioning to the true joint tail costs o(1), which proves the weak limit.

Counting by multiplicity, rather than just by address presence, is the additional operation: write M(d)=#{(a,b)∈A×B : a−b=d}. The first prime contributes (M(d),M(−d)). The ratio list follows directly:
```js
const A=[0,2,15,18,29,32,54,65],B=[0,2,14,20,27,33,54,65],M=new Map,C=new Map;
for(const a of A)for(const b of B)M.set(a-b,1+(M.get(a-b)||0));
const gcd=(a,b)=>b?gcd(b,a%b):a;
for(const d of new Set([...M.keys(),...[...M.keys()].map(x=>-x)])){
 const a=M.get(d)||0,b=M.get(-d)||0,g=gcd(a,b),q=(a/g)+"/"+(b/g);
 C.set(q,1+(C.get(q)||0));
}
if(JSON.stringify([...C].sort())!==JSON.stringify([["0/1",21],["1/0",21],["1/1",23],["1/2",3],["2/1",3]]))throw Error("ratio inventory");
```
The atoms describe a limit under joint low-tail conditioning, not atoms of the unconditioned log-ratio distribution or probabilities of observed consecutive-prime windows.
