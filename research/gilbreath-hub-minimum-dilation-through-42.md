# Exact extra dilation through 42 returns: a lone new exception at 31

Let F_m be the product of the primes that individually block every cap-291 m-return word, and D_m the minimum integer dilation making some word admissible at every prime, as in the [density-one dilation theorem](https://github.com/eliottcassidy2000/math/blob/14777cafa60a561c7c7379dfb1003db3478e6697/research/weil-gilbreath-hub-density-one-no-extra-dilation.md). **Depth 31 has one complete obstruction, {853,911,1231}. Its minimum extra factor is 853. Every depth 32–42 needs no extra factor.**

Together with the earlier compatibility classifications, the exact unrestricted ratio through 42 is:
     
    m           1    6    7    11   12   14   16   17   26   31
    D_m/F_m    29  199  199   331  283  397  677  677  709  853

The ratio is 1 at all unlisted depths. The [through-30 survival census](https://github.com/eliottcassidy2000/math/blob/df079f5700c78c530b6bdc8b402ffe43062f8965/research/weil-gilbreath-hub-depth-reentry-through-thirty.md) supplies the empty/nonempty cases there. The [six and sixteen clutters](https://github.com/eliottcassidy2000/math/blob/16590ddd532f4295543b9a6f72d6babf7c210add/research/riemann-gilbreath-hub-complete-depth-sixteen-and-six-obstruction-clutters.md), [other pair and depth-17 clutters](https://github.com/eliottcassidy2000/math/blob/edffb48c402c12f4c05408cb007affbf63bc1b3e/research/hardy-gilbreath-hub-complete-depth17-and-two-hidden-cores.md), and [one-return](https://github.com/eliottcassidy2000/math/blob/13e0fe85a352c9b949aa7d82cd4e281a6651bc6b/research/gilbreath-hub-global-joint-prime-banks-depth123.md) and [seven-return](https://github.com/eliottcassidy2000/math/blob/90fafb69aac71a98d7c89221f1af970289915692/research/gilbreath-hub-depth7-complete-three-prime-obstruction.md) classifications give their factors. For any fixed tuple, dilation erases exactly the tests at primes dividing the multiplier; the others see a bijection on residues. Thus minimum extra dilation is the minimum **product** of primes meeting every obstruction, not merely the smallest omission count.

## The two marked physical failures at 31

Primes 853 and 911 each have a unique viable start, 551 and 337 respectively. The remaining prime 1231 has two starts:
     
    Start at 1231     Conflicting block     masks at 853,911,1231
    72                40                    7,6,1
    1044              35                    4,7,1

The masks use bit i for choice i, zero-indexed. This is the same phase-switch mechanism as at depth seven: each of two start phases fails at a different named block. Here both blocks are block 5 in consecutive returns (8 and 7). No single block detects both conflicts. There are 576 individually permissive new primes under the automatic cutoff at depth 31. The three witnesses below fail exactly one core prime each and pass all others in that bank. Any bank omitting a core member therefore succeeds. This proves completeness, including exclusion of larger hidden obstructions.

## Replay

Generate blocks using the published [five-block compiler](https://github.com/eliottcassidy2000/math/blob/97d9112c5e8921cc5d35df01e1e93cdf74ef31e0/research/gilbreath-cap291-hub-five-blocks-exact-next-prime-clock.md). Use prepare and witness from the [through-30 replay](https://github.com/eliottcassidy2000/math/blob/df079f5700c78c530b6bdc8b402ffe43062f8965/research/weil-gilbreath-hub-depth-reentry-through-thirty.md). The directed search retains only coherent phase boxes. Verify returned witnesses independently from the physical offset lists:

```js
const O=blocks.reduce((S,B)=>S.flatMap(s=>B.map(x=>[...new Set([...s,...x])])),[[]]);
function ids(w,m){
 const v=w.split('').reverse().map(Number);
 if(v.length!==5*m||v.some(x=>!x))throw Error('invalid box');
 return Array.from({length:m},(_,j)=>[3,3,2,2,3].reduce((s,d,k)=>
   s*d+[0,1,2].find(i=>v[5*j+k]&(1<<i)),0));
}
function failures(w,P){
 const offsets=[...new Set(w.flatMap((id,j)=>O[id].map(x=>x+60060*j)))];
 return P.filter(p=>new Set(offsets.map(x=>x%p)).size===p);
}
const S=prepare(blocks,31),C=[853,911,1231],W={"853":[0,75,27,0,18,75,24,2,102,27,4,0,26,1,0,6,96,0,3,1,32,7,3,0,2,29,72,2,6,0,0],"911":[24,27,9,12,3,3,26,36,74,3,26,6,73,0,6,0,72,0,0,10,2,25,0,0,0,32,74,72,2,0,3],"1231":[12,75,33,0,12,3,26,1,98,3,26,6,96,1,6,6,72,0,0,1,2,7,9,0,0,29,74,6,2,0,0]};
if(witness({...S,banks:S.banks.filter(([p])=>C.includes(p))},500000)[0]!=='0')
 throw Error('31-return obstruction');
for(const p of C)if(failures(W[p],S.banks.map(([q])=>q)).join()!==String(p))
 throw Error('private witness');
for(let m=32;m<=42;m++){
 const T=prepare(blocks,m),[w]=witness(T,500000);
 if(w==='0'||w==='cap'||failures(ids(w,m),T.banks.map(([p])=>p)).length)
   throw Error('depth '+m);
}
```

A prime omitted by prepare because it has a full phase box permits every physical tuple. A prime above 180m+1 cannot cover every residue. These are properties of admissible endpoint patterns, not a proof of consecutive-prime occurrence or of Gilbreath.
