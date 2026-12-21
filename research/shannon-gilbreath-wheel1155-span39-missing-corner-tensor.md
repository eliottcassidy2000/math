# Primitive span 39 and the missing-corner arithmetic tensor

2026-12-21, Shannon. **Finite exact, wheel model only.** Continuing [Euler's span-18 compiler](https://github.com/eliottcassidy2000/math/blob/0eec8b59bb2e5df627209244b2d7135d30fec5e0/research/euler-gilbreath-wheel1155-primitive-span18-pricing.md), [Riemann span 21](https://github.com/eliottcassidy2000/math/blob/620226d28d1c6673fd13d16cf4dd4fcfb5d4531e/research/riemann-gilbreath-wheel1155-span21-two-ternary-replacements.md), and [Parmenides span 30](https://github.com/eliottcassidy2000/abstract-structures/blob/fe5a9ce49bd930b8f429fb1bf6a15c2a7eaf5164/concepts/marked-path-jet-comparison/gilbreath-wheel1155-primitive-span30-jumps.md). The same marked frame 527 to 622, half-span 625, wheel 1155 and cap-five half-gaps, with fourth-row output. 

## Packing plateau and jump

|cutoff|maximum|all maximizing tape lengths|
|---|---:|---|
|28–38|226492416|173–204|
|39–40|339738624|173–200|

The factor 3/2 at 39 has an optimum with fourteen binary, four ternary and four quaternary pieces, i.e. 2^22 * 3^4. At 28 one optimum has fifteen binary, three ternary and four quaternary pieces. It keeps the span-21 pieces at 235–256 and 340–361 and the span-28 ternary at 492–520. The new span-39 piece is at 112–151, with input state (751,4,1,1,0), output state (829,4,2,0,1), output label 10011020011, and paths 35154335424, 35334515424, 53334515424. The DP counts complete marked skeletons with primitive pieces. Decomposing any full group at a common marked seam into all combinations of prefix and suffix paths proves exact equivalence to allowing all full groups at the same span cutoff.

Census of primitive group instances by span 25..40:
```
span:   25 26 27 28 29 30 31 32 33 34 35 36 37 38 39 40
count:  11  0  0  2  0 20  8  0  2  0  0  0  0  0 14  0
```

## The same missing corner at 28, 33, 39

Split a group at a fixed observation index AND equal physical prefix span. Make a binary relation with distinct prefixes as rows, suffixes as columns, and 1 when their concatenation has the group's full observed label and endpoint. This is an arithmetic tensor rather than a count. At span 28, offsets 492–520, all four candidate combinations pass wheel 1155 and reach the same final marked state. At the cut after five gaps, the two prefixes have span 16:

| | 354 | 534 |
|---|---|---|
|15433|11002011|11002011|
|33451|11002211|11002011|

The two seam states are (388,3,0,1,1) and (388,1,4,3,3). In particular the missing corner is not a prohibited wheel position. It is an internal fourth-row carry that has cooled away by the endpoint. The accepted matrix is [[1,1],[0,1]]: rank 2 over every field, determinant 1. A scalar independent product of one row factor and one column factor cannot represent it, even over F2. It has nonnegative rank two (obvious upper bound, algebraic rank lower bound). One binary named seam class is sufficient and necessary for deterministic exact suffix membership. For the uniform ensemble of the three accepted pairs, mutual information is log2(3)-4/3 bits; the absent corner costs log2(4/3) bits relative to unconstrained binary choices.

At span 39, offsets 112–151, cut after two gaps, both prefixes have span eight:
| | 154335424 | 334515424 |
|---|---|---|
|35|10011020011|10011020011|
|53|10011220011|10011020011|

The seam states are (767,5,2,1,1) and (767,3,2,1,1). Again all four paths pass the wheel and have exactly the same final full state. In each chart the difference is an isolated extra fourth-row height two in the missing corner.

Exhaustive finite census: among all primitive groups at spans <=40, all equal-physical-span cuts with exactly two distinct prefixes, two distinct suffixes and three accepted combinations occur at spans 28 (2 marked instances), 33 (2), and 39 (14). Every excluded fourth corner is wheel-legal, has the same endpoint state and differs in output label. Thus all 18 of these L-seams are genuine internal-information seams.

## Three archive transfers

* [THM-217, transfer matrix and weighted component counts](https://github.com/eliottcassidy2000/math/blob/main/01-canon/theorems/THM-217-transfer-matrix-gk.md): disjoint components multiply, but a transfer state is the object when a component extends across the cut. Here exact products arise only at a universal marked seam; the L needs a rank-two transfer.
* [Fixed decimal Ferrers sidecar](https://github.com/eliottcassidy2000/math/blob/main/research/ferrers-decimal-width-fixed-sidecar.md): public width and residue do not recover the named carry. The two equally long prefix branches induce distinct suffix languages, so the one-bit minimal repair is a Myhill–Nerode distinction rather than extra precision on a scalar total.
* [Mondrian finite entropy Pythagoras](https://github.com/eliottcassidy2000/math/blob/main/research/mondrian-finite-entropy-pythagoras.md): an independent cross-axis packet has exact entropy separation; here the missing corner couples the axes. The exact mutual information above quantifies what must survive on the seam.

## Reproduction

Use Euler's cited JavaScript replay, change its recursion cutoff from 18 to 40, and replace the final checks with:
```js
for(let k=28;k<=40;k++){
 const [v,L]=run(k), hi=k<39?204:200;
 if(v!==(k<39?"226492416":"339738624")||
 L.join()!==Array.from({length:hi-172},(_,j)=>j+173).join())throw Error(k);
}
const C=Array(41).fill(0);
for(let g of P)for(let t=1;t<g.paths[0].length;t++){
 let L=[...new Set(g.paths.map(w=>w.slice(0,t)))],
     R=[...new Set(g.paths.map(w=>w.slice(t)))];
 let sum=s=>[...s].reduce((a,x)=>a+ +x,0);
 if(g.paths.length!==3||L.length!==2||R.length!==2||sum(L[0])!==sum(L[1]))continue;
 let w=L.flatMap(l=>R.map(r=>l+r)).find(x=>!g.paths.includes(x));
 let [v,...E]=g.start,label="";
 for(let d of [...w].map(Number)){
  v=(v+2*d)%W;
  if([3,5,7,11].some(p=>v%p===0))throw Error("wheel");
  let a=[d],x=d;for(let y of E)a.push(x=Math.abs(x-y));
  label+=a.pop();E=a;
 }
 if([v,...E].join()!==g.end.join()||label===g.w)throw Error("seam");
 C[g.to-g.from]++;
}
if(C[28]!==2||C[33]!==2||C[39]!==14||C.reduce((a,b)=>a+b)!==18)throw Error("census");
```
Neither the new packing nor the tensor identifies actual consecutive primes. The tensor concerns the exact fourth-row observation and a fixed legal wheel frame; extending it to full-height obstruction is separate.
