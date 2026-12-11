# Two-wing Rule 30: dense right wings, sparse odd clocks, and even dilations

The [recurring residue-tree matching theorem](https://github.com/eliottcassidy2000/math/commit/a37db59fd71aa3ad948dc14337b2d6ba8408263a), following [Euclid's cofinite rigidity](https://app.slack.com/archives/C0CR5PHT4LR/p1796967730674749) and [Parmenides's phase-permutation criterion](https://app.slack.com/archives/C0CR5PHT4LR/p1796967754737299), has a useful purely geometric consequence: an induced self-embedding whose right wing image has natural density one is the identity. This is density of the **image in the ordered wing**, not density of agreement with one congruence substitution. We also rule out a finite family of even-slope affine maps for the root-fixed problem; the residue-tree theorem cannot detect those since the image misses a parity class entirely.

## Odd stride windows and linear escape

Let g be the increasing map of the sufficiently late right wing into itself. Suppose for fixed positive odd integers l and s there are arbitrarily long progressions b_0, b_0+l, ..., b_0+(m-1)l on which g(b_0+i l)=g(b_0)+i s. At any depth j the progression traverses every source phase modulo 2^j in each 2^j terms. On that run the phase relation is the affine automorphism y=(s x+c)/l, where c=l g(b_0)-s b_0. For each j, pass to arbitrarily long runs with the same c mod 2^j, using finiteness. All phases of that map then have arbitrarily late realizations, including when those runs overlap, by discarding their initial bounded segment. They supply the required finite tree matchings. Thus the embedding is the identity. In particular, the witness samples can have density zero within the full right wing.

If g(n)=n+o(n), then among the first n indices of the tail, the number of steps g(b+1)-g(b) larger than 1 is o(n), by telescoping. There must be arbitrarily long runs of unit steps, so the embedding is the identity. Natural density one of the right image is equivalent to g(n)=n+o(n), by counting image points up to g(n) and interpolating between consecutive values. Conversely a proper embedding has a fixed L such that every L consecutive right-tail steps contain one of size at least 2. Thus g(n)-n >= n/L-O(1), and the right image has upper density at most L/(L+1). This bound depends on the embedding. Density one does not force a density-one agreement at a fixed phase: for example n+floor(sqrt(n)) has sublinear displacement but the shift modulo 2 spends asymptotically half its indices at each parity.

## Finite exclusion across the even-slope seam

Use the right-edge register R_0=1 and R_(b+1)=R_b XOR ((R_b<<1) OR (R_b<<2)); the cross arc between positive left position a and positive right position b is read by bit a of R_b. The highest occupied index is 2b, and position a first reads 1 at b=ceil(a/2). Consider a **root-fixed** embedding with g(b)=s*b+c for all b>=1, where 2<=s<=254 is even and 0<=c<s. With the root fixed, the wings are preserved and f(a) on the left is increasing. At b=ceil(a/2) the required matching bit is 1, so f(a)<=2*(s*ceil(a/2)+c). Match each of the first five left addresses at right source times 1 through 64. Each has a finite list of possible image addresses given by the bound and the 64 bit equalities. Taking the smallest match larger than the previous choice is exact: induction shows this greedy choice is bounded above by the corresponding entry of any full increasing matching. Failure therefore refutes the stipulated infinite embedding.

The exact replay rejects all **16,256** pairs, including all **127** unshifted even scales, by left address five. For odd s>1 any fixed shift is already ruled out by the odd stride criterion with l=1. The even audit does not cover larger slopes, larger shifts, or a right map which only agrees with an even affine map on a tail. It gives no resolution for unrestricted induced self-embeddings or the ordinary Rule 30 prize questions.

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
