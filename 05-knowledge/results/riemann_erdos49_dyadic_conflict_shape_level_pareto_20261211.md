# Erdős #49: the sharp tradeoff between prime-pair shapes and lifted tests

2026-12-11. In the conditional matching method for the [small-cofactor Hall barrier](https://github.com/eliottcassidy2000/math/commit/187e5ea543f4e1435be47100a403caec49b44b0e), there are two distinct resources: the number of affine prime-pair hypotheses, and the number of labelled dilation levels used to extract conflicts. The sharp Pareto points for this raw edge-coefficient method are

| Distinct affine shapes | Labelled shape-level tests | Largest dyadic exponent needed |
| --- | --- | --- |
| 3 | 8 | 5 |
| 4 | 7 | 4 |

In each row the lowest cofactors are at least 2. Fewer than three shapes or fewer than seven tests cannot pay the coefficient log 4. With three shapes, no bank restricted to exponent at most four can pay it, even if all eligible tests for those shapes are used. These are optima for the stated conditional conflict-count method; they are not lower bounds on what an entirely different proof could use.

## Model and the two banks

A shape (r,b) means q and p=2^r q−b both prime, where 1≤b<2^r is odd. At level a≥1 it supplies the edge

    2^a p < 2^(a+r)q,   totient difference = 2^(a−1)(2^r−b−1) ≥0.

Thus a strict chain cannot keep both endpoints (ties count). Under the uniform pair asymptotic for that shape, an interval of length H close to X contains edge count (w C₂+o(1)) H/log²X, where

    w = 2^(1−a−r) ∏_(ℓ odd prime dividing b) (ℓ−1)/(ℓ−2).

Here C₂ is the twin-prime constant without the factor at 2. The power of two comes from the interval length H/2^(a+r) for q and the factor 2 at the prime 2. Other local factors change only when ℓ divides b. A single uniform hypothesis can be used at all the constant rescalings belonging to that shape.

Write A=(1,1), B=(2,3), C=(2,1), D=(3,3). The three-shape bank uses A and B at a=1,2,3 and C at a=1,2. Its normalized coefficient is (7/8)+(7/8)+(3/8)=17/8. The four-shape bank uses A, B, C each at a=1,2 and D at a=1. Its coefficient is (3/4)+(3/4)+(3/8)+(1/4)=17/8, the same. The elementary product through prime 101, with tail lower bound 100/101, gives (17/8)C₂>1.39137>log 4.

Edges are distinct since the endpoints specify their two exponents and their odd prime parts. Two different edges sharing an endpoint require three fixed affine prime forms, after restricting to a fixed congruence class when necessary. At a shared high endpoint the other two forms have negative intercepts, and proportionality forces identical shapes because b is odd and the slopes are powers of two. At a shared low endpoint the inverse forms have positive intercepts, so proportionality again forces the same odd b and then either identical shapes or a nontrivial power-of-two multiple, which cannot give two large primes. One low and one high occurrence gives opposite signs of intercept, so there is no proportional case. The usual [fixed-form upper sieve](https://terrytao.wordpress.com/2015/01/21/254a-notes-4-some-sieve-theory/) bounds the nonproportional triple overlaps by O(H/log³X) for the required windows H≥X exp(−O(√log X)); one may sieve at a small fixed power of H. Discarding overlapping edges thus retains the leading coefficient as a matching. The [local Hall integration for the dyadic block](https://github.com/eliottcassidy2000/math/commit/6106babd27c3b6ccd9691db53b3029fadb0ca600) applies without any separate prime-triple hypothesis. The required lower pair estimates themselves remain unproved.

## Why the frontier is sharp

The starting weights, at a=1, are 1/2 for A and B and at most 1/4 for every other shape. For r≤4 this follows by listing odd b. For r≥5 it follows from (ℓ−1)/(ℓ−2)≤ℓ^(1/3) at ℓ≥5: a possible factor at 3 gives the crude bound (2/3^(1/3))2^(−2r/3)<1/4. Each increase of a halves the weight. Two shapes of any kind therefore have total weight at most 2, even across all levels. The six largest individual weights over all shapes and levels are 1/2 twice and 1/4 four times, also totaling 2. The factors at 3,5,7 imply 2C₂<log 4.

With three shapes that omit A or B, the total across all levels is at most 1+1/2+1/2=2. With both A and B, a third shape can contribute at most the geometric sequence (1/4,1/8,…) and the seven largest weights across the three still total only 2. Under the extra restriction a+r≤4, the contributions of A and B are at most 7/8 and 3/4. The third can add at most 3/8: C reaches this, a shape with r=3 has only its starting level, and r≥4 is unavailable. That total is exactly 2 again. Finally with a+r≤3 the complete inventory is A at a=1,2 and B,C at a=1, totaling only 3/2. This proves both depth claims.

The distinction between an affine *shape* and its *labelled application* is the same counting discipline as retaining a mark in the tournament dictionary: three uniform predicates need not give just three distinct local comparisons.

## Finite replay

The seven-test bank below is listed with A at all three levels and C only at a=1, which gives the same coefficient and largest exponent as the seven-test bank above. The check counts conflicts and isolated edges, not the conjectural asymptotic.

```js
const N=600000, P=new Uint8Array(N+1).fill(1);P[0]=P[1]=0;
for(let p=2;p*p<=N;p++)if(P[p])for(let n=p*p;n<=N;n+=p)P[n]=0;
const seven=[[1,1,1],[2,1,1],[3,1,1],[1,2,3],[2,2,3],[1,2,1],[1,3,3]];
const eight=[[1,1,1],[2,1,1],[3,1,1],[1,2,3],[2,2,3],[3,2,3],[1,2,1],[2,2,1]];
function measure(bank){
 let edges=[],keys=new Set(),deg=new Uint8Array(N+1);
 for(const [a,r,b] of bank)for(let q=3;q*2**(a+r)<=N;q+=2){
  if(!P[q])continue;const p=2**r*q-b;
  if(!P[p])continue;const x=2**a*p,y=2**(a+r)*q;
  if(!(x<y&&2**(a-1)*(p-1)>=2**(a+r-1)*(q-1)))throw Error("conflict");
  const key=x*(N+1)+y;if(keys.has(key))throw Error("duplicate edge");keys.add(key);
  deg[x]++;deg[y]++;edges.push([x,y]);
 }
 return [edges.length,edges.filter(([x,y])=>deg[x]===1&&deg[y]===1).length];
}
console.log({seven:measure(seven),eight:measure(eight)});
```
