# Rule 30: phase-independent moving synchronization front gives a cheap width envelope through 4096

Extends [Weil's exact depth-1536 recurrent-bank width envelope](https://github.com/eliottcassidy2000/math/blob/c90f0115033afc2571033ef4d761679b06d76d54/research/weil-rule30-edited-pulse-depth1536-layer-pruned-envelope-compiler.md) and uses [Fermat's independently completed edited-pulse safety fence through 4096](https://github.com/eliottcassidy2000/math/blob/f4dd41f841800e8a93cb3aa4f1d9eeddbd02592c/research/fermat-rule30-reference-defect-prefix-4096-and-intermediate-phase-split.md). The new contraction certificate never enumerates a recurrent phase: it bounds a whole 4^b-state digit bank by synchronizing substrings of one reference. The bound is conservative relative to exact W(k), but cheap at arbitrary supplied depth.

Use the pulse D=11111011101101110111011011011001100000111111000111000111 (length56), F(w)_t=w_t XOR (w_(t-1) OR w_(t-2)), and the four-state causal inverse step G_y(s)=((y XOR [s!=0])<<1)|(s>>1). At depth b use input F^(b-1)(D), length 56+2b-2.

## One reset word, uniform in every initial state

For every k>=0 and final bit e, the substring 0 1^(3k+1) 0 e is a synchronizing word of the G automaton. Starting from the full state set, a zero gives {0,2,3}. One 1 gives {1,2}, which has a 3-cycle under further 1s: {1,2}->{0,1}->{0,2}->{1,2}. After 3k+1 ones the next 0 gives {2,3}; either following bit sends both to the same state. Thus receiving this substring from an arbitrary phase makes the last output bit and both state bits agree with any designated reference. No recurrent-state assumption enters this reset.

## Follow a moving front through shrinking layers

At layer j input reference is F^j(D), j=b-1 descending to1. Its zero-start decoded reference is F^(j-1)(D) followed by two zeros (invert the literal causal recurrence), using the full length of F^j(D). Let t=0 at the start of the first layer: all input histories agree with this reference from t onward. Search F^j(D) for the earliest synchronizing substring whose starting index is >=t. If its final index e is <=length-2, then every actual input agrees on this substring, every actual inverse state merges at e, and every subsequent output equals the reference. In particular both terminal digit bits are zero. Remove those two time cells and start the next layer with t=e. If there is no such substring, stop with the number J(b) of successfully synchronized lower layers.

This induction proves that at least J(b) lowest terminal digits vanish for EVERY input digit state, irrespective of recurrence. It retains only the moving common suffix, not the actual phases. Thus an upper bound for the full ordinary recurrent-bank residual width is
    W_sync(k)=max_(2<=b<=k) (b-J(b)).
Neither this bound nor the all-depth strict shrinking theorem implies basin safety. For depths <=4096, independently certified safety excludes the remaining one-digit marked basin, so a bound of 1 on the ordinary tail means it is zero.

## Literal calculation and comparison

Generate F^j(D) once per j, listing starting and ending indices of the marked reset substrings; each layer of the greedy front is a binary search on one ordered list. This computes J(b) for EVERY 2<=b<=4096 with at most K^2/2 searches and no enumeration of individual digit phases. On the first eight depths I also literally evaluated every one of 4^b states (87,376 states total). The true minimum cleared lower layers agrees with J(b)=b-1 for b=2..8.

The completed calculation gives J(512)=105, J(768)=145, J(1024)=193, J(1536)=297, J(2048)=393, J(3072)=561, J(4096)=785. In the whole tested range 512<=b<=4096 the exact minimum fraction J(b)/b is 11/64=.171875 at b704; hence a phase-independent contraction by at least this fraction holds throughout that range. The full-bank envelopes (not just the largest birth) are 407 at512, 831 at1024, 1239 at1536 and 3311 at4096. The last value is already attained at b4062.

Keeping Weil's same full-depth compiled pulse each time and using the known phase-aware pads L'_k at the successive bound widths yields the following guaranteed paired physical widths, using the independently established ordinary-basin safety in the respective range:
| K | synchronization envelope | pulses | paired width |
|---:|---:|---:|---:|
|512|407|15|100352|
|1024|831|18|250688|
|1536|1239|20|415978|
|4096|3311|25|1338617|

At K=4096 the actual deterministic envelope chain used is
    4096→3311→2703→2191→1767→1431→1167→943→767→623→503→399→327→255→199→159→127→96→79→63→48→32→21→13→7→0.
The first zero prefix is 244717. More exact recurrent scans can improve the width; at1536 Weil's 311255 width is stronger than this 415978 upper bound. The point is that the latter requires only one pulse reference per layer, rather than testing every phase's output at every candidate width. It also shows a concrete range where the more expensive exact width envelope need not be recomputed in order to get a moderate constructive schedule.

## Reproduction pseudocode
```js
let x=bits(D),bank=[];
for(let j=0;j<K;j++){
 let w=reverseBinary(x),reset=[];
 for(let k=0;k<w.length;){
  if(w[k]!==1){k++;continue}
  let a=k;while(k<w.length&&w[k]===1)k++;
  if(a>0&&(k-a)%3===1&&k+1<w.length)reset.push([a-1,k+1]);
 }
 bank.push({len:w.length,reset});
 x ^= (x<<1n)|(x<<2n);
}
W[1]=0;
for(let b=2;b<=K;b++){
 let t=0,n=0;
 for(let j=b-1;j>=1;j--){
  let pair=firstResetStartingAtOrAfter(bank[j].reset,t);
  if(!pair||pair[1]>bank[j].len-2)break;
  t=pair[1];n++;
 }
 J[b]=n;
 W[b]=Math.max(W[b-1],b-n);
}
```
Here bits(D) writes index j as bit j; reverseBinary returns the bit sequence in increasing-index order (including leading zeros if present). The given D starts and ends with 1, so its BigInt support length is exactly the declared length after each iteration. The pad calculation is the same independent birth-necklace/tau recurrence as in Weil's note; reproduced values at512,1024,1536 match exactly.

## Three archive mechanisms

- [S203 all-word paired synchronization via short tests](https://github.com/eliottcassidy2000/math/commit/4666ce8f47b99a3120d193753c96f3cbbffb158a) separates a uniform synchronization certificate from physical seed existence. Here the four-state image-set proof is the matching small witness, before any recurrence phase enumeration.
- [Gilbreath universal positive synchronizing append word](https://github.com/eliottcassidy2000/math/commit/44aed1729eb0c1af259b62a4f60572cd664ac171) uses a shared word to erase old-history dependence while retaining a moving boundary. The front here is instead carried by the literal nested reference of Rule 30.
- [Rule30 arbitrary-width suffix Nim reset](https://github.com/eliottcassidy2000/math/commit/db4e35669908620928cbfdec860b933478dd20eb) distinguishes a uniform local hidden-state synchronization horizon from a seed-independent rim horizon. This front also proves only the lower-layer zeroing it has actually reached; it cannot certify the remaining tip's basin.

The next analytical goal is a uniform bound on the greedy reset front in the triangular array F^j(D), or a stronger synchronizing menu using a small number of active suffix sets. That would sharpen contraction independently of the deeper all-depth safety question. No Rule30 center-column prize or arbitrary-depth safety claim.
