# Every distance on the two named seven-row startup banks

For each required distance d≥1, the exact linear transmission cost on the named eight physical addresses is the same for [the clean eight-predicate wheel](https://github.com/eliottcassidy2000/math/blob/21bd94695ddc5e1034198bbb6dcac2cf01c82ad9/research/gilbreath-seven-row-eight-wheel-five-report-exact-splices.md) and [the five-primality-site bank with any one site erased](https://github.com/eliottcassidy2000/math/blob/00b7754e1d73674c01983923057006a5248f39bf/research/cauchy-gilbreath-seven-rows-eight-bit-packet-exact-rank.md). In each model it is

    ceil(d/1)+ceil(d/2)+ceil(d/4)+ceil(d/8)+ceil(d/16) + indicator(3≤d≤6).

For distances 1–22 the successive costs are

    5, 6, 9, 10, 13, 14, 15, 16, 20, 21, 23,
    24, 27, 28, 30, 31, 36, 37, 39, 40, 43, 44.

From distance 7 onward, adding 16 to the requested distance costs exactly 31 more reports. These are transmission costs on the fixed physical bank and the stated observer, not physical-read minima or a conclusion about the infinite prime sequence. The five-primality-site model tolerates a lost primality check in addition to the color-report fault budget.

## Why both banks reduce to the same finite code problem

The clean wheel contains all nonzero differences in the span of `4,24,40,64,128`; their full splices are already checked in the linked clean-wheel result. The one-missing-primality model contains all nonzero differences in the span of `1,4,8,48,128`. Thus any distance-d packet restricts to a dimension-five linear code of distance at least d. Each bank also has five clean linear reports sending all its forbidden differences to nonzero words. Composing the corresponding clean reports with any binary linear dimension-five code of distance d supplies exactly the same length on the whole discrepancy set. The different forbidden sets and different physical-coordinate minima make no difference to the transmission length at any distance.

## Evaluating the code length

The Griesmer lower bound follows by successively taking a minimum-weight word, deleting its support, and using the residual code. Its dimension drops by one, and of the two representatives differing by the deleted word at least one uses no more than half the deleted positions. The residual distance is therefore at least the ceiling of half the old distance. This yields the five-term ceiling sum. The [previous exact distance ladder](https://github.com/eliottcassidy2000/math/blob/189f1fbbafb4c2741f2617c95a9dc95c80ea2851/research/riemann-gilbreath-seven-row-eight-address-distance-ladder.md) proves the four exceptions at d=3,4,5,6, as well as equality at 1 and 2.

For the other base distances, the replay below verifies explicit dimension-five generator columns for odd d=7,9,11,13,15,17,19,21. Parity appending gives every intervening even d, with matching length. The d=17 construction is the 31-column simplex plus the five units. For d=19 and 21 take two simplex copies and delete all nonzero points of subspaces of dimensions (4,3,1) or (4,2,1), respectively, with no triple intersection, counting multiplicity. A linear form is one on at most 13 or 11 of the deleted columns, respectively, giving the claimed distance. Concatenating another simplex preserves optimality whenever the ceiling bound is attained because it adds 16 to every nonzero weight and 31 to both lengths. The consecutive base distances 7–22 cover all residues modulo 16.

## Replay

Use the `actualMasks` array from the linked clean-wheel replay and the `proj` array from the one-missing-primality replay as the two indicated inputs.

```js
function verify(cleanMasks,lossMasks) {
 const w=x=>x.toString(2).replaceAll("0","").length;
 const V=Array.from({length:31},(_,i)=>i+1);
 const rows=(x,R)=>R.reduce((z,y)=>z+(w(x&y)&1),0);
 const G=d=>[1,2,4,8,16].reduce((z,i)=>z+Math.ceil(d/i),0);
 const Z={"7":[16,17,18,19,20,21,22,23,24,25,26,27,28,29,30],"9":[22,28,20,15,29,17,30,26,27,6,25,31,12,19,8,13,1,4,11,24],"11":[30,12,11,25,17,27,14,23,3,5,28,31,2,16,10,24,13,4,29,9,15,8,22],"13":[29,23,8,9,20,24,10,1,6,11,22,15,19,30,26,17,27,28,7,12,16,25,5,14,3,4,2],"15":[7,19,9,24,22,21,4,25,31,12,13,27,10,8,5,23,17,18,2,14,29,20,30,1,15,3,26,28,6,11],"19":[20,21,22,23,24,25,26,27,28,29,30,31,4,5,6,7,9,10,11,12,13,14,15,16,17,18,19,20,21,22,23,24,25,26,27,28,29,30,31],"21":[18,19,20,21,22,23,24,25,26,27,28,29,30,31,2,3,4,5,6,7,9,10,11,12,13,14,15,16,17,18,19,20,21,22,23,24,25,26,27,28,29,30,31]};
 Z[17]=V.concat([1,2,4,8,16]);
 for(const [d0,B] of Object.entries(Z)){
  const d=Number(d0);
  if(B.length!==G(d)||V.some(x=>rows(x,B)<d))throw Error("code failed at "+d);
  const p=Z[d].reduce((b,c)=>b^c,0),E=B.concat(p);
  if(E.length!==G(d+1)||V.some(x=>rows(x,E)<d+1))throw Error("parity failed at "+d);
 }
 const checks=[
  [cleanMasks,113,[4,24,40,64,128],[7,11,16,96,128]],
  [lossMasks,150,[1,4,8,48,128],[7,8,35,67,128]]
 ];
 for(const [M,n,A,R] of checks){
  const S=new Set(M);let W=[0];for(const a of A)W=W.concat(W.map(x=>x^a));
  if(S.size!==n||new Set(W).size!==32||W.slice(1).some(x=>!S.has(x))||M.some(x=>!rows(x,R)))
   throw Error("wrong fixed discrepancy set");
 }
}
```
