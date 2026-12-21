# Tenth disjoint row-155 uniform block

The nine-block limit for relabeling a particular seed does not extend to distinct 76-read designs. Here are **ten pairwise disjoint balanced blocks** of 76 physical XORs, each with every pair distance 40. The first nine are [Neményi's banks](https://github.com/eliottcassidy2000/math/blob/9364a059f987b802a3fb18b494050037f3b48286/research/nemenyi-gilbreath-row155-684-distinct-reads-walsh-trade.md); the new tenth changes the cut profile rather than trying another relabeling. It avoids every one of the previous 684 cuts. This passes the [nine-cut bottleneck for a fixed seed](https://github.com/eliottcassidy2000/math/blob/ccfa574db06cd059882285f3e034706d8bb2ab32/research/lagrange-gilbreath-row155-nine-disjoint-uniform-blocks.md).

I used [affine four-column trades](https://github.com/eliottcassidy2000/math/blob/0a495fee24289f2813c265e3d5759bf8080c257f/research/cauchy-gilbreath-row155-76-distinct-physical-xor-reads.md), prioritizing trades that remove overlap with the union and permitting sideways trades. Existence is independently checked from the final masks, without relying on the search trace. All masks are linear functions of the indexed 15 coordinates, with the physical lift of the original word bank. The 760 reads have distance 400. Puncture one cut: 759 distinct reads correct 199 lies and are optimal even when repetitions are allowed, by the parity-corrected pair bound at distance 399. The old zero-XOR triple is still available for distances 397 and 398 at 756 and 757 reads respectively. This is a finite read-budget result.

```js
const C=[0,1,2,4,8,14,16,32,64,96,128,256,512,1024,1216,2048,4096,8192,16384,16400];
const M=[847,2639,2993,3877,3883,4281,4790,5501,5723,6008,6553,7062,7287,7626,7652,7794,8626,9107,9591,9963,10076,10428,10909,11347,11604,11748,11864,12399,12446,12910,13989,14248,14791,15304,15527,16267,17454,17823,17868,18334,18417,19237,19243,19615,19650,20126,20209,20947,21221,21318,21673,22182,22601,22900,22906,23260,25031,25173,25211,25580,25906,26851,27114,27368,27708,28989,29905,29961,30416,30466,31034,31282,31509,31757,32262,32513];
const P=[[0,1,2,3,4,5,6,7,8,9,10,11,12,13,14,15,16,17,18,19],[0,12,5,2,3,4,18,7,8,9,10,17,16,14,13,1,15,11,19,6],[8,12,2,5,3,4,13,7,0,9,19,15,1,6,18,16,11,17,10,14],[0,17,4,3,5,2,6,7,8,9,13,1,16,14,10,12,15,11,18,19],[8,12,5,3,4,2,13,9,0,7,18,15,16,6,19,11,17,1,14,10],[0,12,4,2,3,5,19,7,8,9,14,15,16,13,10,11,17,1,18,6],[0,12,2,3,4,5,19,9,8,7,10,11,1,14,13,16,15,17,6,18],[0,15,3,5,4,2,6,7,8,9,14,16,1,10,13,11,17,12,18,19],[8,11,5,2,3,4,14,9,0,7,18,1,17,19,6,15,12,16,13,10]];
const T=[14793,28513,19660,13993,12367,3787,18079,29274,20146,6478,1877,17701,23310,7354,5019,9784,8007,2987,11933,26185,27195,31028,20643,27206,26939,28899,17535,23629,24067,2738,30472,30091,27033,14552,16263,15383,13169,1950,27110,7656,23336,12070,13733,879,22225,23444,10645,25047,25578,29396,17858,26576,11602,13366,20647,445,25900,6002,7293,12004,14252,23093,8815,15586,21372,19708,22001,29726,5078,8446,2393,14961,23276,27269,32026,19827];
const bit=x=>{let b=0;for(;x;x&=x-1)b^=1;return b};
const evals=m=>C.reduce((s,x,i)=>s|(bit(x&m)<<i),0);
const inv=new Map(Array.from({length:32768},(_,m)=>[evals(m),m]));
const B=P.map(p=>M.map(m=>{
 let v=C.reduce((s,x,i)=>s|(bit(x&m)<<p[i]),0);
 if(v&1)v^=(1<<20)-1;
 if(!inv.has(v))throw Error("not a linear read");
 return inv.get(v);
}));
B.push(T);
const used=new Set();
for(const bank of B){
 if(bank.length!==76)throw Error("length");
 for(const m of bank){
  if(used.has(m))throw Error("repeated cut");
  used.add(m);
  if(C.reduce((a,x)=>a+bit(x&m),0)!==10)throw Error("balance");
 }
 for(let i=0;i<20;i++)for(let j=0;j<i;j++)
  if(bank.reduce((s,m)=>s+bit((C[i]^C[j])&m),0)!==40)throw Error("distance");
}
if(used.size!==760)throw Error("union");
```
