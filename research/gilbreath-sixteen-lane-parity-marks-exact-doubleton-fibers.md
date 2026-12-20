# Exact savings from parity marks on the sixteen prime lanes

[Euler closes the 128 zero-plus-singleton banks](https://github.com/eliottcassidy2000/math/blob/8457d5d59759aca4497740431e5e52953cf64372/research/euler-gilbreath-sixteen-lanes-all-double-phase-fibers.md) for genuine prime panels. A known parity changes the relevant obstruction from singletons to **doubletons**. The corresponding banks also all close, and a parity mark saves exactly one read in every doubly marked fiber. More generally any partition into b nonempty named blocks with one parity per block saves exactly b reads, no more.

Use the same rank modulo 16, initial prime modulo 16, and lag 32. The sixteen bits compare the mod-4 signs of the first and last sixteen primes in the 48-prime window. Full-panel parity is the product of the mod-4 signs on those two outer blocks. The result assumes that parity (or the specified block parities) is supplied exactly and free; it is not a way to compute that mark without reading. No claim is made about the integer Gilbreath wall.

## Exact observer criterion

A nonzero supplied parity immediately rejects zero. If all b parities are zero, read all but one lane in each block; the remaining bits follow from their own parities. On a zero transcript no algorithm may omit two lanes of the same block if that named doubleton occurs in the same marked fiber. Therefore zero plus all within-block doubletons forces exactly 16−b reads. Conversely if a within-block doubleton is missing, leave both its lanes unread and one lane in every other block. A nonzero completion of the all-zero readings with the promised parities would have to be that missing doubleton. This gives a fixed test using 16−b−1 reads. Thus the presence of these witnesses is necessary as well as sufficient for the stated worst-case value, provided the zero word is present (when zero is absent no read is needed).

For full-panel parity, the first fiber to require fifteen reads is (rank phase 13, initial residue 9), at terminal prime **434,151,269**; the closing doubleton is lanes 11,14. All 128 fibers require fifteen by **1,376,095,031**, the terminal prime of lanes 7,8 in phase 6, residue 3. With two supplied parities, the first and all-fiber cutoffs for exactly fourteen reads are:
```
first eight / last eight    348654391   1140078937
even lanes / odd lanes      357870439   1245256021
```
At the complete singleton cutoff from Euler's note, the same one-read saving is exact for the parity of **any nonempty subset**, even if lanes outside it have no parity promise: the original singletons force the outside lanes individually, and the doubletons force all but one inside.

## Exact replay

Use [Gauss's segmented sieve](https://github.com/eliottcassidy2000/math/blob/47d8b8f1f2ee01381720deea24e39a3b07665e53/research/gauss-gilbreath-sixteen-lanes-double-phase-witnesses.md) with N=1500000000 and replace the witness predicate, table and final output by these changes. The sieve, ring, shifted word h and phase calculation are unchanged.

~~~js
// Before the sieve loop:
const cols=new Int16Array(65536).fill(-1);
let c=0;
for(let a=0;a<16;a++)for(let b=a+1;b<16;b++)cols[(1<<a)|(1<<b)]=c++;
cols[0]=120;
tab=Array.from({length:128},()=>new Int32Array(121));
let sizes=new Uint32Array(128),closing=null;
// Replace its witness block:
if(i>=L+n-1 && cols[h]>=0){
  const start=i-L-n+1,phase=start%n,u=ring[start&63],r=phase*8+u,col=cols[h];
  if(!tab[r][col]){
    tab[r][col]=p; ++got;
    if(++sizes[r]===121 && !first) first=[phase,2*u+1,p,h];
    if(got===128*121) closing=[phase,2*u+1,p,h];
  }
}
// After the sieve:
const cuts=Array.from({length:2},(_,k)=>tab.map(row=>{
  let c=0,v=row[120];
  for(let a=0;a<16;a++)for(let b=a+1;b<16;b++){
    if(k ? (a&1)===(b&1) : (a<8)===(b<8)) v=Math.max(v,row[c]);
    c++;
  }
  return [v];
}).flat()).map(x=>[Math.min(...x),Math.max(...x)]);
if(got!==15488 || first.join()!=="13,9,434151269,18432" ||
   closing.join()!=="6,3,1376095031,384" ||
   JSON.stringify(cuts)!=="[[348654391,1140078937],[357870439,1245256021]]")
  throw Error("parity witness replay");
~~~

The table dimensions are 128×(1+120); witness completion was recorded over the genuine odd-prime sequence, with no randomness or Euler-tour condition. At 200m, 400m and 800m the counts were 11,905, 14,526 and 15,417, respectively. This is a finite read-budget theorem; the variation distance or limiting frequency of the phase fibers does not enter.
