# The sharp mixed-bank count does not need a prime shore

[Euler's intermediate-distance construction](https://github.com/eliottcassidy2000/math/blob/dde58a1e31fc83420687835b767890dcdb56f9ed/research/euler-bsd-quaternion-intermediate-mixed-bank-sharp-prime-shores.md) reaches the lower count by distributing Hamilton cycles on a prime-sized leaf shore. The prime restriction can be removed. There is also an improved sufficient condition for **even m at odd d**.

Let k roots, m≥k leaves, and 2≤d≤k. The minimum number of distinct mixed triangle reads is exactly
```
d [binom(m,2)+binom(k,2)]
```
under either of these sufficient conditions:
```
m odd:   (m−1)(d−1) ≥ 2(k−1) ceil(d/2)
m even:  (m−1)(d−1) ≥ d(k−1).
```
Here the required switching-class distance is d. The label scheme and [volume gap](https://github.com/eliottcassidy2000/math/blob/1f1e967d34bc9cda4c13385306d003fadeb3186e/research/bsd-quaternion-multiroot-trimmed-bank-optimal-gap.md) do not change. For instance at d=3 the even condition is m−1≥3(k−1)/2 instead of m−1≥2(k−1). No prime or prime-power hypothesis is used.

## The decoder interface

The single-edge lower bound still applies: each mixed triangle pays for one same-shore edge and each such edge must be read at least d times. Use one common root a, assign each leaf pair to d−1 additional roots, and measure each root pair on d leaves. It suffices that each other root b receive a d-edge-connected graph G_b of the assigned leaf pairs, as in Euler's construction.

Indeed the XOR of aij and bij cancels the leaf-edge bit and reads a difference across ij in G_b. In the a-star gauge, if a root-to-leaf vector is not constant its cut forces at least d raw errors, since the two reads for distinct ij are disjoint for fixed b. If all such vectors are constant, the d copies on any leaf edge agree, as do the d copies on any root edge. A zero word then forces all gauged edges zero. Equivalently the d-path decoder works with 2t+f<d: each raw read corrupts at most one path estimate for the given difference; align the copies with the recovered differences and decode by majority. No read of the common anchor is assumed noiseless.

## Odd shore: Walecki cycles by pair-sum classes

Write m=2l+1. Use leaves ∞ and Z_(2l). Start with
```
∞, 0, −1, 1, −2, 2, …, −(l−1), l−1, −l, ∞.
```
Shift the finite entries by j=0,…,l−1. Each internal edge of a shifted cycle has endpoint sum 2j−1 or 2j, and all edges of each of these two sum classes occur: the counts are l and l−1. The two neighbors of ∞ also run through all finite leaves. Thus these cycles partition the complete graph for **every** odd m. Give each cycle to d−1 consecutive distinct roots in a cyclic roster of k−1 roots, advancing the roster by d−1 each time. Each root gets at least floor((m−1)(d−1)/(2(k−1))) cycles. Each of its cuts has at least two edges from each cycle, proving the sufficient condition.

## Even shore: consecutive round-robin factors, in pairs and a triangle

Write N=m−1 (odd) and use leaves Z_N plus ∞. In factor M_a match ∞ to a and pair other finite labels i,j when i+j=2a. These N perfect matchings partition the complete graph. Two factors M_a,M_b form a Hamilton cycle whenever b−a is a unit modulo N: rescale to 0,1, and their alternating traversal is ∞,0,2,−2,4,−4,…,1,∞. Differences 1 and 2 are always units.

**Any d consecutive factors form a d-edge-connected graph.** If d is even, take adjacent pairs, each a Hamilton cycle. If d is odd, take three consecutive factors and pair the rest. Each pair among the first three factors is Hamiltonian. For a cut of odd shore size, every matching crosses at least once. For an even cut, each crossing count is even and no two of the first three factors can both cross zero times. Hence that block of three contributes at least four on an even cut and at least three in every case. This yields the asserted d on every cut. The graph is d-regular, so the distance certifying its use is tight at a singleton cut.

Allocate one cyclic block of d factors to each of the k−1 nonanchor roots. Place starts according to the mechanical word
```
floor((i+1)(k−1)/N) − floor(i(k−1)/N),   i modulo N.
```
Every window of length d contains at most ceil(d(k−1)/N) starts by telescoping and periodicity. Thus no factor is assigned to more than d−1 roots. Fill unused slots of each factor with arbitrary other distinct roots; this only adds edges to their graphs and brings each leaf pair to exactly d measurements. This proves attainment under the even inequality.

The construction turns the [round-robin labels](https://github.com/eliottcassidy2000/math/blob/ee03f9c1e55fbe5f1b1b0cec2d353d5fb1aee74d/research/bsd-quaternion-tournament-noisy-triangle-bank.md) into a query allocation rather than just a way to separate real volumes, and uses the [Harary cut-decoder](https://github.com/eliottcassidy2000/math/blob/b770a7219a3eb749e12faa80d8653c9bdd640a8f/research/bsd-quaternion-intermediate-mixed-bank-harary.md) without paying for extra reads. This is finite determinant-model arithmetic, not a global BSD rank claim.

## Small checks of the even-shore construction

```js
for(let m=4;m<=14;m+=2){const N=m-1,inv=(N+1)/2,edge=(a,b)=>b===N?a:((a+b)*inv)%N;
for(let d=2;d<=m-1;d++){
 const E=[];for(let a=0;a<m;a++)for(let b=a+1;b<m;b++)if(edge(a,b)<d)E.push([a,b]);
 let best=m;for(let R=1;R<1<<(m-1);R++){let c=0;for(const [a,b] of E)c+=((R>>a)^(R>>b))&1;best=Math.min(best,c);}
 if(best!==d)throw Error([m,d,best]);
}
}
for(let N=3;N<=59;N+=2)for(let w=1;w<=N;w++)for(let d=2;d<=N;d++)if(d*w<=N*(d-1)){
 const C=Array(N).fill(0);
 for(let i=0;i<N;i++)if(Math.floor((i+1)*w/N)>Math.floor(i*w/N))for(let j=0;j<d;j++)C[(i+j)%N]++;
 if(Math.max(...C)>d-1)throw Error([N,w,d]);
}

```
