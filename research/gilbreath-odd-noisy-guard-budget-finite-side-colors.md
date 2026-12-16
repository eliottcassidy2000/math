# Finite residue side information does not lower the noisy odd-wall guard budget

Combine the [general scale-count tradeoff](https://github.com/eliottcassidy2000/math/blob/3b01264bd3478bd5fb7915b2c46c63328d9bccd9/research/gilbreath-guard-scale-count-three-regime-noise-tradeoff.md) with the odd wall parity seen in the prime-2 cone. Take any sequence of positive odd wall heights starting at 1, scale it by a positive integer L, and take fixed nonnegative integer guard starts. For current wall b and clean known guard g, the next clean response is |Lb−g|. In each round allow f arbitrary wrong reports, s erasures, and integer additive noise of magnitude at most e on the remaining reports. Set d=2f+s+1.

**Theorem.** The minimum fixed guard count for exact streaming recovery of every such odd tape is:
- L≤e: impossible.
- e+1≤L≤2e+1: 2d.
- L≥2e+2: d.

All three bounds are unchanged if the decoder also receives any fixed finite coloring of the current wall height for free. In particular, even arbitrarily many *fixed* residue digits (any finite collection of moduli, possibly far larger than the measurement precision) do not improve the table. A trusted history-dependent comparison is outside this claim.

## Why a finite color cannot help

Two different same-color heights are distinguishable exactly when at least d guard coordinates have clean responses more than 2e apart. In every other coordinate their bounded integer noise intervals intersect. If there are at most 2f+s separated coordinates, the adversary uses up to s erasures on them and divides the rest into at most f changes per candidate.

For any finite coloring choose distinct positive b₋,b₊ of the same color and the same residue modulo 4. Their midpoint m is odd, and their half-separation is at least 2. In particular for a residue modulo q one may use b₋=1 and b₊=1+4q, so m=1+2q. Start with enough wall entries equal to 1 that every guard is in [0,L]. Denote its state here by g. Consider two possible histories from this common prefix:
```
I:  append m
II: append 1, then m
```
The states before testing the pair (b₋,b₊) are Lm−g and Lm−(L−g), respectively. Both lie between Lb₋ and Lb₊. Thus the two clean response gaps are exactly 2g and 2(L−g). In each history the candidate pair agrees on all side information through the contested round. If L≤e, no guard distinguishes the pair. If L≤2e+1, an integer g cannot satisfy both g>e and L−g>e. The two histories therefore need disjoint sets of d distinguishing guards. For larger scales the single-pair argument still needs at least d.

These are restrictions on genuine absolute-difference cones with an odd wall and even tail. Any finite positive odd boundary word ending in a singleton is realized by building backwards: start each parent at its named wall height, and add the entries of its already constructed child, in order, to form successive parent entries. Each parent folds to that child and has even entries after its first. The realized cones are synthetic, not consecutive-prime examples.

## Matching constructions

For L≥e+1, use d integral guards in each parity class, meaning starts congruent to 0 and L modulo 2L. A clean odd wall flips both classes each round. For any candidate pair of odd heights, its scaled midpoint is an integral multiple of L. Guards in the opposite parity class lie at least L away from it. Inside the pair, their response gap is at least 2L; outside it, it is also at least 2L because any two odd heights differ by at least 2. Thus d coordinates separate every pair by more than 2e. Starting guards may be made distinct by adding different multiples of 2L.

For L≥2e+2 choose d starts congruent to e+1 modulo L. Their phases stay ±(e+1) modulo L regardless of the signs at the folds. They stay at least e+1 away from every possible midpoint (an integral multiple of L), so every coordinate distinguishes. Decode and recompute all clean next states rather than propagating a noisy response.

For example, with bounded error ±1, one erasure, and one arbitrary wrong report, d=4. The odd guard budget is impossible at scale 1, eight guards at scales 2 and 3, and four at scale 4 or above. These counts remain even if the current wall mod 4 is read by a separate [compensated-interval graph](https://github.com/eliottcassidy2000/math/blob/e31625c813ffc57b8f04e982f969b3f0b51f7026/research/gilbreath-staggered-defect-reads-exact-wall-cut.md). This is the [marked trace distinction](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/exact-vs-noisy-traces/README.md) in a concrete case: extra injective information at one layer does not necessarily separate the two branches relevant to the next noisy read. The table does not bound actual prime wall heights.

## Replay

The lower-gap identity was tested at 13,454 integer phases across error radii through six and residue moduli through 31. Another 329,252 checks test both upper constructions over pairs up to height 19.
```js
let lower=0,upper=0;
for(let e=0;e<=6;e++)for(let L=1;L<=2*e+3;L++){
  for(let q=1;q<=31;q++){
    const a=1,b=1+4*q,m=1+2*q;
    for(let g=0;g<=L;g++){
      const gap=h=>Math.abs(Math.abs(h-L*a)-Math.abs(h-L*b));
      const A=gap(L*m-g)>2*e,B=gap(L*m-L+g)>2*e;
      if(A!==(g>e)||B!==(L-g>e)||(L<=e&&(A||B))||
        (L<=2*e+1&&A&&B))throw Error('lower');
      lower++;
    }
  }
  for(let a=1;a<=15;a+=2)for(let b=a+2;b<=19;b+=2){
    const gap=g=>Math.abs(Math.abs(g-L*a)-Math.abs(g-L*b));
    for(let g=0;g<=L*20;g++){
      if(L>=e+1&&g%L===0&&gap(g)<=2*e&&gap(g+L)<=2*e)
        throw Error('groups');
      if(L>=2*e+2&&[e+1,L-e-1].includes(g%L)&&gap(g)<=2*e)
        throw Error('phase');
      upper++;
    }
  }
}
if(lower!==13454||upper!==329252)throw Error('census');
```
