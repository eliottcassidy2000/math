# All 64 raw seam tapes on actual consecutive primes

[Weil’s eight-lane prime fibre](https://github.com/eliottcassidy2000/math/blob/a230ef00369b404ff8255c2a0e17fb260244788d/research/weil-gilbreath-near-dyadic-prime-shore-fibres-and-fault-budget.md) realizes all possible **output** lanes, but its eight representatives need not realize all hidden raw reads. At the same depth 13 and output length 7, the 64 blocks below have the same 14 named shore bits (little-endian mask 10962) and start phase 17 mod 60. Their six unread prime-residue bits realize **all 64 assignments**, with eight assignments for each output lane. The last block to complete this fibre in the segmented scan starts at 125,972,117. Ordinary trial division independently checks every intervening odd candidate of all 64 blocks. Each output is the parity of the **literal** iterated absolute differences at depth 13.

Consequently the exact hybrid read budgets, with distinct physical reads, hold both for the model and for these actual prime blocks. A read is one of the six unknown raw parities or seven named output parities; the eleven-read bank is not claiming to find the integer magnitudes.

| Wrong bits | Flagged erasures | Fixed | Adaptive |
|---:|---:|---:|---:|
| 0 | 0 | 3 | 3 |
| 0 | 1 | 4 | 4 |
| 0 | 2 | 7 | 5 |
| 0 | 3 | 11 | 8 |
| 1 | 0 | 7 | 7 |
| 1 | 1 | 11 | 10 |

Two wrong bits remain impossible even if all thirteen sites are read. In particular, adding raw bits does **not** improve [Hardy’s adaptive one-lie barrier](https://github.com/eliottcassidy2000/math/blob/6bb61cbf7e1570a34d70ab040cfdc91c3efbe293/research/hardy-gilbreath-adaptive-phase-read-lower-bound.md). It does make correction of one lie plus one erasure possible; output reads alone have full distance just three.

## A cycle with two doubled edges

Taking output parity differences removes the affine offset. The six raw flips act on pairs of output phases, respectively (2,3), (0,3), (0,1), (1,2), (2,3), (0,3), phases numbered 0 to 3. They are edges of a square, with two doubled edges. Hence for any fixed bank the cross-output distance is the minimum over distinct phases u,v of
```
number of selected output reads at u and v
+ shortest u-v path cost,
```
where a selected raw edge costs one and an unselected raw edge costs zero. Indeed any unobserved raw change set with different output decomposes into paths joining pairs of odd-degree vertices and some cycles. Its total cost is at least the weight of one path with its two output endpoints; conversely a single shortest path realizes its pair, since all 64 inputs occur. This formula works for every graph with independent hidden edge bits and repeated reports of its boundary bits.

To achieve distance four here, phase 3 must be read, as must both reads of phases 0 and 2 and all four raw edges incident to 3. If phase 1 is read just once, both its incident raw edges must be read, making twelve reports. If phase 1 is read twice, eleven suffice and form the unique minimum bank. With phase 3 having only one output copy, a single raw edge incident to it is an unconditional distance-four upper bound even at full readout.

For adaptive reads, store two sets of possible raw tapes (zero lies spent or one spent) plus the unused report mask and remaining erasures. The replay branches over the two bit answers and, if available, a flagged erasure. A state is solved exactly when all possible tapes have the same named output. This is an exact finite calculation and does not rely on treating distinct reads as independent. There is no bound here on the left edge of the infinite prime array.

## Replay

```js
const roots=[16535357,28710797,23691077,17655257,15311717,1977557,2009957,12839357,32191877,23987237,12593597,5077517,22884317,9666257,4008377,58497077,14362577,55565957,1487777,19854137,35328077,2974997,3943757,76564997,11109557,30423017,7195157,83117477,22950197,33048497,77006777,48395057,122079497,22665317,20360897,125972117,36083417,61155917,116415197,45543977,4337,67413677,663437,7773917,34959557,3794897,33936677,25062137,14774597,6055037,1549937,28620377,40611617,6943877,33749057,61266617,120552977,27608057,34341677,70743437,8129477,4658237,62088317,2840777];
const isPrime=x=>{if(x<2)return false;if(x%2===0)return x===2;for(let p=3;p*p<=x;p+=2)if(x%p===0)return false;return true;};
const F=roots.map((p,k)=>{
 const a=[];for(let x=p;a.length<20;x+=2)if(isPrime(x))a.push(x);
 if(a[0]!==p||p%60!==17)throw Error("prime block");
 const raw=a.reduce((m,x,i)=>m|(((x>>1)&1)<<i),0);
 if(((raw>>7)&63)!==k||((raw&127)|((raw>>13)<<7))!==10962)throw Error("shores");
 let w=a.map(x=>(x-1)/2);for(let i=0;i<13;i++)w=w.slice(1).map((x,j)=>Math.abs(x-w[j]));
 const y=w.reduce((m,x,i)=>m|((x&1)<<i),0);
 let check=0;for(let j=0;j<7;j++){let z=0;for(let h=0;h<=13;h++)if((h&13)===h)z^=raw>>(j+h);check|=(z&1)<<j;}
 if(check!==y)throw Error("shadow");
 return [k,y];
});
if([...new Set(F.map(x=>x[1]))].sort((a,b)=>a-b).join()!=="12,21,38,63,64,89,106,115")throw Error("lanes");
const n=13, all=(1n<<64n)-1n, avail=(1<<n)-1;
const Q=Array.from({length:n},(_,k)=>F.reduce((m,[x,y],i)=>m|((k<6?x>>k:y>>(k-6))&1?1n<<BigInt(i):0n),0n));
const Z=[...new Set(F.map(x=>x[1]))].map(v=>F.reduce((m,[,y],i)=>m|(y===v?1n<<BigInt(i):0n),0n));
const pop=x=>x.toString(2).replaceAll("0","").length;
const D=F.filter(([,y])=>y!==F[0][1]).map(([x,y])=>x|((y^F[0][1])<<6));
const fixed=[];
for(let d=1;d<=5;d++){
 let best=14,c=0,example=0;
 for(let bank=1;bank<=avail;bank++){
   const t=pop(bank);if(t>best||D.some(x=>pop(x&bank)<d))continue;
   if(t<best){best=t;c=0;example=bank;}c++;
 }
 fixed.push([best,c,example]);
}
if(JSON.stringify(fixed)!=="[[3,20,448],[4,8,960],[7,1,8128],[11,1,8179],[14,0,0]]")throw Error("fixed");
function adaptive(lie,erasures){
 const memo=new Set();
 function can(a,b,bank,depth,h){
  const u=a|b;if(Z.some(z=>(u&z)===u))return true;if(!depth)return false;
  const key=[a,b,bank,depth,h].join();if(memo.has(key))return false;
  for(let i=0;i<n;i++)if(bank>>i&1){
   const q=Q[i],p=all^q,next=bank^(1<<i);
   if(h&&!can(a,b,next,depth-1,h-1))continue;
   if(can(a&q,(b&q)|(lie?a&p:0n),next,depth-1,h)&&
      can(a&p,(b&p)|(lie?a&q:0n),next,depth-1,h))return true;
  }
  memo.add(key);return false;
 }
 for(let d=0;d<=13;d++)if(can(all,0n,avail,d,erasures))return d;
 return null;
}
const cases=[[0,0],[0,1],[0,2],[0,3],[1,0],[1,1]];
if(cases.map(x=>adaptive(...x)).join()!=="3,4,5,8,7,10")throw Error("adaptive");
```
