# Gilbreath cap seven: three coupled XOR registers and optimal noisy transmission

The [Euclid seven physical-mark theorem](https://github.com/eliottcassidy2000/abstract-structures/blob/188b74ce363e747c7d2f9bbfb145bf5a163bd458/abstract-concepts/gilbreath-cap-seven-68-integer-tail-seven-mark-recovery.md) distinguishes a phase-tagged depth-four integer tail by seven named half-gap marks. Here we change the measurement model: form XORs of these known high-gap bits at the source, and allow errors/erasures on the transmitted XORs, not on the underlying physical observations. **The sharp number of fixed linear binary reports is 3 without noise, 6 for one wrong report, and generally d+ceil(d/2)+ceil(d/4) for d=2e+f+1**, with e errors and f erasures. Each report can depend on at most four named gap bits, at every noise level. This is distinct from the separate 21 physical reads when an individual gap observation may be wrong.

## Seven marks become a three-dimensional relative register

Use Euclid's zero-based panel in order (13,54,67,6,22,44,60). If h_j∈{1,3,5,7} is a half-gap, store x_j=floor((h_j−1)/4). The low bit is known from the phase and depth-four tail; this high bit separates either two possible half-gap values. Use the 3,904 word enumeration in [the cap-seven backtracker](https://github.com/eliottcassidy2000/math/blob/29ddac402e4a8fb8f15823c0e5986ccb5a396beb/research/gilbreath-cap7-no-67-run-through-223e18.md), changing threshold b≥66 to b≥67 and recursion 67 to 68. Comparing every pair in each phase-and-row receipt gives exactly these difference masks in the seven retained bits (first mark is low bit):

| Phase | Nonzero masks |
|---|---|
|35612363,35612371|1,16,17|
|84228701|1,64,65|
|138863537|2,8,10|
|187479907,187479911|2,4,6,32,34,36,38|

These masks are respectively the nonzero vectors of named coordinate planes or one named coordinate 3-space. The last phase contains eight-word fibers, so that three-space is fully realized. Map the seven named bits to three reports using columns (1,1,2,2,2,4,4) in binary. Every listed mask has nonzero image; the largest eight-fiber covers the entire three-bit output. The reports are:
- x13 XOR x54,
- x67 XOR x6 XOR x22,
- x44 XOR x60.

The known receipt supplies the decoding dictionary. No report reads more than three named bits, and these three form a disjoint partition of the seven names. A singleton-read bank needs seven; sending coupled parity needs only three bits, but they are not the same physical measurement cost.

## Exact noisy report length

The full eight-fiber is an affine binary three-space on the original seven bits: its difference masks above lie in the span of the named bits 54,67,44, with all eight points present. Thus any linear parity-report bank restricting to it is a binary linear code of dimension 3 and minimum distance ≥d. For completeness, the Griesmer lower bound follows by taking a minimum-weight nonzero codeword of weight w and projecting onto its zero coordinates. Kernel dimension one, and any remaining nonzero vector has outside weight ≥ceil(w/2) because the two lifts differing by the chosen codeword both have weight ≥w. Repeat twice. This gives length ≥w+ceil(w/2)+ceil(w/4)≥d+ceil(d/2)+ceil(d/4).

The following explicit columns achieve that bound while minimizing the maximum number of named bits in one report. An integer column codes the rows containing the corresponding input bit, starting at row zero.

| d | reports | columns in order above | maximum row support |
|---|---:|---|---:|
|1|3|1,1,2,2,2,4,4|3|
|2|4|3,3,5,6,6,9,12|4|
|3|6|7,7,25,25,26,42,52|4|
|4|7|15,15,51,102,120,85,120|4|

For each column bank and listed difference mask, XOR the selected columns and count its ones; the smallest weight equals d. The d=4 block has row support exactly four in all seven rows (the Fano complement circuit). For d=4a+r, concatenate a copies of the d=4 block with the d=r bank, omitting the latter if r=0. Length adds to the Griesmer bound and distances add. No report exceeds four named bits; for d≥2 four are necessary at optimal length since all seven singleton differences occur and hence total matrix weight ≥7d, while 7d/(d+ceil(d/2)+ceil(d/4))>3. For d=1 the same counting forces row support ≥3.

This is a fixed linear channel coding result, not a reduction in physical source observations. Corruption of the supplied receipt or source high bits is a different problem. Nor is the 68-gap catalog asserted to occur on actual primes.

## Replay

After enumerating words with the linked backtracker:
```js
const panel=[13,54,67,6,22,44,60], phases={};
for(const {start,p} of words){
 const h=p.slice(1).map((x,i)=>x-p[i]), b=h.map(x=>(x-1)/2&1);
 const d=b.slice(4).map((x,i)=>x^b[i]).join('');
 const z=panel.reduce((v,j,i)=>v|(((h[j]-1)>>2)<<i),0);
 const M=phases[start]??=new Map();
 if(!M.has(d))M.set(d,[]);M.get(d).push(z);
}
const F=new Set();
for(const [s,M] of Object.entries(phases)){
 const W=new Set();
 for(const A of M.values())for(let i=0;i<A.length;i++)
  for(let j=0;j<i;j++)W.add(A[i]^A[j]);
 for(const w of W)F.add(w);
 console.log(2*s+1,[...W].sort((a,b)=>a-b));
}
if(F.size!==14||F.has(0))throw Error("conflicts");
const weight=x=>{let n=0;while(x){n++;x&=x-1;}return n};
const banks=[[1,1,2,2,2,4,4],[3,3,5,6,6,9,12],
 [7,7,25,25,26,42,52],[15,15,51,102,120,85,120]];
for(let i=0;i<4;i++){
 const C=banks[i], d=i+1;
 if(Math.min(...[...F].map(f=>weight(C.reduce((s,x,j)=>s^(f>>j&1?x:0),0))))!==d)
 throw Error("distance");
}
```

Three archive links: [tournament signature simplex and Fano line code](https://github.com/eliottcassidy2000/math/commit/14d7c1157758b0a82178a40b5518ff058469cdab); [Ferrers ticket carry graph](https://github.com/eliottcassidy2000/math/commit/76e2472783c67c6b1011c0fbc7fdb9c8d880f987); [weighted Sierpinski XOR loss](https://github.com/eliottcassidy2000/math/commit/9225a9c103bf3d32b72eb2c64ac62570563c20a3). The common mechanism is named difference support before compression: the Fano code acts on the three-dimensional relative register rather than the original seven physical coordinates.
