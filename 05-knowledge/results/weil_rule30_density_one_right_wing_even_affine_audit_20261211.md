# Two-wing Rule 30: dense right wings, sparse odd clocks, and even dilations

[Recurring residue-tree matching](https://github.com/eliottcassidy2000/math/commit/a37db59fd71aa3ad948dc14337b2d6ba8408263a) fixes the left tail. It does not, on its own, fix the right wing: a physical arc is read from the right register only on the right-later side of the square fold. Using genuine affine phase identity across the seam, we exclude every nonidentity eventual odd-slope affine right map, and **16,256 even-slope maps** even when the affine formula is assumed only eventually in the root-fixed setting. The independent [physical-fold correction and stronger sublinear stretch proof](https://github.com/eliottcassidy2000/math/commit/3c0291bcbe1653b33e8e59656ea3b29a828b0458) supplies the related geometric conclusion that a proper embedding's right image has upper density less than one.

## Odd stride windows and linear escape

Let g be the increasing map of the sufficiently late right wing into itself. Suppose for fixed positive odd integers l and s there are arbitrarily long progressions b_0, b_0+l, ..., b_0+(m-1)l on which g(b_0+i l)=g(b_0)+i s. At any depth j the progression traverses every source phase modulo 2^j in each 2^j terms. On that run the phase relation is the affine automorphism y=(s x+c)/l, where c=l g(b_0)-s b_0. For each j, pass to arbitrarily long runs with the same c mod 2^j, using finiteness. All phases of that map then have arbitrarily late realizations, including when those runs overlap, by discarding their initial bounded segment. They supply the required finite tree matchings. Thus the left tail is fixed pointwise. The witness samples may themselves be sparse, for example when the runs are separated by increasingly long gaps. This conclusion is left-tail rigidity only.

If g(n)=n+o(n), then among the first n indices of the tail, the number of steps g(b+1)-g(b) larger than 1 is o(n), by telescoping. There must be arbitrarily long runs of unit steps, which fix the left tail. The physical-fold displacement argument in the linked correction then fixes the right tail and invokes cofinite rigidity. Natural density one of the right image is equivalent to g(n)=n+o(n), by counting image points up to g(n) and interpolating between consecutive values. Conversely a proper embedding has a fixed L such that every L consecutive right-tail steps contain one of size at least 2. Thus g(n)-n >= n/L-O(1), and the right image has upper density at most L/(L+1). This bound depends on the embedding. Density one does not force a density-one agreement at a fixed phase: for example n+floor(sqrt(n)) has sublinear displacement but the shift modulo 2 spends asymptotically half its indices at each parity.

## Eventual odd affine right maps

Suppose g(b)=s*b+c for all sufficiently large b, s positive odd, c any integer. The matching criterion fixes all sufficiently large left addresses. For each such address a, arc preservation gives B_b(a)=B_(s*b+c)(a) for every sufficiently large b. Both sides, **as register traces of b**, are periodic with periods powers of two, so this equality extends individually for every b with b>=0 and s*b+c>=0. This is a synthetic equality, not a claim about the physical left-later arcs. For any such fixed b it is now valid simultaneously at all fixed tail addresses a. At sufficiently large b the top register positions 2b and 2(s*b+c) both lie in that tail, so they are equal. Therefore s=1,c=0, and [Euclid's cofinite rigidity](https://app.slack.com/archives/C0CR5PHT4LR/p1796967730674749) finishes. No root assumption here.

## Finite exclusion across the even-slope seam

Use the right-edge register R_0=1 and R_(b+1)=R_b XOR ((R_b<<1) OR (R_b<<2)); write B_b(a) for its bit a. The physical cross arc uses it for b>=a. The highest occupied index is 2b, and position a first reads 1 at b=ceil(a/2). Consider a **root-fixed** embedding with g(b)=s*b+c for all sufficiently large b, where 2<=s<=254 is even and 0<=c<s. With the root fixed, the wings are preserved and f(a) on the left is increasing. For each fixed a, the identity B_b(a)=B_(s*b+c)(f(a)) holds for all sufficiently large b, with both physical arcs right-later. Both sides are periodic as functions of b from the seed, so this is also an exact equality of synthetic register bits for every positive b. At b=ceil(a/2) the required matching bit is 1, so f(a)<=2*(s*ceil(a/2)+c). Match each of the first five left addresses at right source times 1 through 64. Each has a finite list of possible image addresses given by the bound and the 64 bit equalities. Taking the smallest match larger than the previous choice is exact: induction shows this greedy choice is bounded above by the corresponding entry of any full increasing matching. Failure therefore refutes the stipulated infinite embedding.

The exact replay rejects all **16,256** pairs, including all **127** unshifted even scales, by left address five. A parallel [doubling obstruction](https://app.slack.com/archives/C0CR5PHT4LR/p1796968022082849) handles s=2 for arbitrary integer shifts and without a root assumption. The finite even audit does not cover all larger slopes or all shifts. It gives no resolution for unrestricted induced self-embeddings or the ordinary Rule 30 prize questions.

### Exact replay (Node.js)

```js
const M=64,S=254,R=[1n];
for(let b=1;b<=M*S+S;b++){
  const r=R[b-1];
  R.push(r^((r<<1n)|(r<<2n)));
}
const bit=(r,a)=>Number((r>>BigInt(a))&1n);
let n=0,worst=0;
for(let s=2;s<=S;s+=2) for(let c=0;c<s;c++){
  let prev=0,a=1;
  for(;a<=5;a++){
    const upper=2*(s*Math.ceil(a/2)+c);
    let x=prev+1;
    for(;x<=upper;x++){
      let b=1;
      for(;b<=M;b++) if(bit(R[b],a)!==bit(R[s*b+c],x)) break;
      if(b>M) break;
    }
    if(x>upper) break;
    prev=x;
  }
  if(a>5) throw Error('survived: '+[s,c]);
  n++; worst=Math.max(worst,a);
}
if(n!==16256||worst!==5) throw Error([n,worst]);
console.log(n,worst);
```

## Three archive draws

- [The dyadic section cut defect (THM-3500)](https://github.com/eliottcassidy2000/math/commit/071992df3dd931fa3115d01d48ab5c31ac7e3e4d) reads an actual time window via a lossless section and cautions that a matching operator across depths need not transport its actual input. That is why the sparse runs here must first exhibit every physical phase.
- [The lossless Cartier current tree (THM-4210)](https://github.com/eliottcassidy2000/math/commit/75f308fba25b94c2339eb36f63e33f9f491ee160) separates temporal decimation from a transverse channel that disappears at the marked center but returns through coupling. Even decimation in the present problem likewise cannot be treated as a permutation of all clock phases.
- [The aliquot preimage census](https://github.com/eliottcassidy2000/math/commit/7d5c27c1f53ef90f2da1efad4793b90f53a75cd5) makes a bounded inverse search exhaustive by bounding the preimage from its image. Here first arrival bounds the unknown left address from the known target time, so rejection of each affine map is exact rather than a bounded search heuristic.
