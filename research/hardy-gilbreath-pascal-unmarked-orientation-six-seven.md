# If the Pascal orientation is unmarked, six adaptive raw sites beat seven fixed

The [original rise clock](https://github.com/eliottcassidy2000/math/blob/1bdb970b9cbaf85efab0e28b739fdbb504a5e925/research/gilbreath-pascal-rise-clock-sharp-parity-witnesses.md) uses the lower-triangular subset matrix P on state columns. The transpose gives a different clock. Motivated by the [orientation discrepancy in the pair replay](https://app.slack.com/archives/C0CR5PHT4LR/p1797804907780169), ask a different question: the observer is not told which clock applies; can it nonetheless distinguish the reference toggle word from every weight-at-most-three alternative? A raw input is positive if it is either of the two encodings of the marked word. The observer may read **individual raw coordinates** without noise. Exactly **seven fixed sites** or **six adaptive sites** are necessary and sufficient. Allowing one lie makes distinct singleton queries impossible, even with all twelve sites.

The marked raw words are 1774 and 3846 (site 1 is the low bit). There are 560 distinct bad words across the two orientations. The familiar five-site bank {1,2,3,4,12} fails on both references without a supplied orientation. Raw 14 in the transposed model agrees with 1774 on those sites; its transposed inverse is 9 (weight two). Raw 2406 in the original model agrees with 3846; its original inverse is 262 (weight three).

A fixed optimal bank is {1,2,3,4,6,10,12}. For feedback, read site 4 first. If it reports one, the only viable marked reference is 1774: read the remainder of {1,2,3,4,10,12}. If site 4 reports zero, read the remainder of {2,3,4,6,12}, testing against 3846. The lower bounds are hitting-set statements over the supports of the differences from the two references. The smallest bank certifying 1774 alone has six sites even against honest replies, so adaptivity cannot beat six on that branch. The four six-site banks certifying 1774 each miss some bad alternative to 3846. Consequently no fixed six-site bank certifies both.

For the one-lie impossibility, the original reference 1774 and the legal bad input 3822 differ only at site 12, and 3822 is the original encoding of toggle mask 14. Even adaptive reads of all physical sites cannot distinguish under one possible wrong reply if no singleton may be reread.

## Replay

```js
const pop=x=>x?1+pop(x&(x-1)):0;
function pascal(x,t){
 let y=0;
 for(let i=0;i<12;i++)for(let j=0;j<12;j++)
  if((i&j)===(t?i:j)&&(x>>j&1))y^=1<<i;
 return y;
}
const refs=[pascal(2062,0),pascal(2062,1)];
const bad=[...new Set(Array.from({length:4096},(_,d)=>d)
 .filter(d=>pop(d)<=3).flatMap(d=>[pascal(d,0),pascal(d,1)]))];
if(refs.join()!=="1774,3846"||bad.length!==560||refs.some(r=>bad.includes(r)))throw Error("model");
const ok=(s,r)=>bad.every(b=>s&(b^r));
const fixed=Array.from({length:4096},(_,s)=>s).filter(s=>refs.every(r=>ok(s,r)));
const size=Math.min(...fixed.map(pop));if(size!==7||fixed.filter(s=>pop(s)===size).length!==14)throw Error("fixed");
const lower=Array.from({length:4096},(_,s)=>s).filter(s=>pop(s)<=6&&ok(s,refs[0]));
if(lower.join()!=="2575,2830,3087,3342")throw Error("adaptive lower");
if(!ok(2575,1774)||!ok(2094,3846)||!(1774&8)||(3846&8))throw Error("adaptive upper");
if(pascal(14,0)!==(1774^2048))throw Error("one-lie witness");
```

## Why transpose cannot be dismissed as relabeling

The twelve Pascal indices are the Boolean submask ideal {0,…,11}. Its unique minimum is 0, while its two maximal elements are 7 and 11. A simultaneous permutation taking P to its transpose would be an order reversal on this poset, impossible because the numbers of minimal and maximal elements differ. On a full dyadic block the submask order is reversed by bit complementation; cutting at twelve destroys that symmetry. Thus the finite singleton premium is not explained away by a relabeling of the original coordinates. The distinction is analogous to [physical and abstract tournament relabelings](https://github.com/eliottcassidy2000/math/blob/22ffa118bd9bea634c404c628512398608c294e9/research/hardy_petersen_physical_hamilton_cycles_vs_singer_20261213.md): an abstract reverse operation need not preserve the physical read geometry. This is an unmarked **finite parity** model, not an alternative prime model or a proof of Gilbreath.
