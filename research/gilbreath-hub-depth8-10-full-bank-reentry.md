# The joint hub language reappears at eight, nine, and ten returns

The full individually permissive bank is empty at depths [six](https://github.com/eliottcassidy2000/math/blob/438af0617338fd58d1c93da163ea340a02c38bb2/research/gilbreath-hub-box-depth456-and-two-slot-obstruction.md) and [seven](https://github.com/eliottcassidy2000/math/blob/263aa442af619ff244d3b7e8c4ca2bb1a3a6f49a/research/gilbreath-hub-seven-unique-triple-two-block-certificate.md), but it is **nonempty at each of depths eight, nine, and ten**. Reselecting primes at each depth makes the language different from a fixed-wheel prefix tree. The following are explicit accepted tuples, in the previous zero-based order of the 108 physical return words:

```
depth  relevant individually permissive primes   witness
 8     173      47,81,101,101,59,106,93,104
 9     198      47,104,71,102,24,107,93,71,107
10     218      101,80,65,102,4,105,89,71,93,104
```

The first moment of recovery is exactly eight after the two empty depths. No survivor count at the recovered depths is asserted, and no count of actual prime runs is implied.

## A short certificate

A selected physical tuple survives p iff its endpoint offsets, translated by 60060 per slot, do not occupy every residue modulo p. The bank retains p iff at least one start phase has some physically allowed return at each of the m slots. These two tests are independent computations. Above 180m+1 all tuples are automatic. The direct replay deliberately does not use the box search used to discover the witnesses. In the discovery search, keep a current box of available words, propagate each prime's phase boxes against it, skip a prime if one of its phases already contains that current box, and branch on the prime with fewest remaining phases. Stop when that box meets all primes by containment, rather than counting its union with other solutions.

```js
// Generate blocks with the five-block replay linked in the depth-six note.
let O=[[]];for(const B of blocks)O=O.flatMap(A=>B.map(Q=>[...A,...Q]));
O=O.map(w=>[...new Set(w)]);
const ps=[];for(let p=2;p<=1801;p++)if(ps.every(q=>p%q))ps.push(p);
for(const [m,n,word] of [[8,173,[47,81,101,101,59,106,93,104]],[9,198,[47,104,71,102,24,107,93,71,107]],[10,218,[101,80,65,102,4,105,89,71,93,104]]]){
 const offsets=word.flatMap((i,j)=>O[i].map(o=>o+60060*j));
 let count=0;
 for(const p of ps.filter(p=>p>=17&&p<=180*m+1)){
  const good=new Uint8Array(p);
  for(const w of O){
   const bad=new Uint8Array(p);for(const o of w)bad[(p-o%p)%p]=1;
   for(let r=0;r<p;r++)if(!bad[r])good[r]=1;
  }
  if(!good.some((x,r)=>x&&Array.from({length:m},(_,j)=>good[(r+60060*j)%p]).every(Boolean)))continue;
  count++;
  if(new Set(offsets.map(o=>o%p)).size===p)throw Error("witness "+m+" "+p);
 }
 if(count!==n)throw Error("bank count "+m);
}
```

For each finite bank, per-prime start phases synchronize by CRT with the *word fixed*. The result does not say one integer realizes infinitely many independently selected phases or that a Gilbreath boundary has been crossed.
