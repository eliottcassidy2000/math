# Nine disjoint minimum-period XOR blocks on the row-155 words

Start from the [76 distinct physical reads](https://github.com/eliottcassidy2000/math/blob/0a495fee24289f2813c265e3d5759bf8080c257f/research/cauchy-gilbreath-row155-76-distinct-physical-xor-reads.md). There are nine pairwise disjoint images under the full seven-class label action. Stacking any r<=9 therefore gives **76r distinct XOR reads with exact distance 40r**, with no read reused. No ten images of this *particular* block can be disjoint: one orbit type has only nine allowable columns, and each image uses one. Other minimum blocks are not constrained by that last upper bound.

The seven classes are A=[2,3,4,5], B=[7,9], X=[8], Y=[0], L=[10,13,14], R=[6,18,19], F=[1,11,12,15,16,17]. A permutation within each class, optionally exchanging X with Y and L with R, preserves the four independent affine circuits A, B+X+Y, L+X, and R+Y. Equivalently the resulting physical cuts can be checked directly against the 15 independent coordinate words, as below. Normalize each transformed cut by complement so word zero is zero. This keeps all distances unchanged.

## Certificate

Each listed 20-entry permutation maps old labels to new labels. Reconstruct its new 15-bit linear mask from the unit word evaluations. The replay checks the four remaining word evaluations, balance, all pair distances, and global distinctness.

```js
const C=[0,1,2,4,8,14,16,32,64,96,128,256,512,1024,1216,2048,4096,8192,16384,16400];
const M=[29905,2639,3877,19243,4281,8626,7062,10909,7652,11636,11754,12399,20209,13989,31034,14791,19650,15304,16267,31509,17823,18334,20126,19615,21673,25906,22182,27708,22900,22906,25211,31751,30472,7587,28883,30416,847,18417,12910,20813,23106,29710,20257,15249,190,22757,25540,5751,11606,7283,6012,25570,26861,11467,6122,9849,7512,10021,19029,16044,21468,11858,9565,28983,31288,29959,32264,25065,27366,8886,10649,5011,5340,18860,6715,18251];
const P=[[8,15,5,4,2,3,14,9,0,7,6,17,16,19,18,12,11,1,13,10],[8,15,4,3,2,5,14,7,0,9,6,11,16,19,18,12,17,1,10,13],[8,12,3,2,4,5,10,7,0,9,6,17,15,18,19,1,11,16,13,14],[8,16,4,3,2,5,13,7,0,9,18,12,17,6,19,15,11,1,14,10],[8,11,3,4,2,5,10,9,0,7,6,12,15,18,19,17,16,1,14,13],[0,16,4,5,2,3,19,7,8,9,10,1,15,13,14,12,17,11,6,18],[0,1,4,2,3,5,18,7,8,9,10,12,16,14,13,17,11,15,19,6],[0,12,5,2,4,3,19,7,8,9,13,15,17,10,14,16,11,1,18,6],[0,12,2,5,3,4,18,9,8,7,13,16,11,10,14,15,1,17,6,19]];
const par=x=>{let r=0;for(;x;x&=x-1)r^=1;return r;};
const masks=new Set();
for(const p of P){
  const bank=[];
  for(const m of M){
    const a=Array(20);for(let i=0;i<20;i++)a[p[i]]=par(m&C[i]);
    const w=a.map(b=>b^a[0]);let y=0;
    for(let j=0;j<15;j++)if(w[C.indexOf(1<<j)])y|=1<<j;
    if(C.some((c,i)=>par(y&c)!==w[i])||w.reduce((s,v)=>s+v,0)!==10||masks.has(y))throw Error("cut");
    masks.add(y);bank.push(y);
  }
  for(let i=0;i<20;i++)for(let j=0;j<i;j++)
    if(bank.reduce((s,y)=>s+par(y&(C[i]^C[j])),0)!==40)throw Error("pair");
}
if(masks.size!==684)throw Error("total");
```

For the upper bound within this block orbit, the normalized type 0000226 (taking the minimum across complement and the shore exchange) has nine masks: choose the two ones on each of the three-element L and R classes, and include all of F. The other classes have zero ones, so complement or shore exchange creates no new normalized type members. Each block image uses one. For the larger, unrestricted question, enumerating all 6,004 balanced physical masks gives a minimum pairwise separation count of 3,030, for example at labels 8 and 6. Therefore any repetition-free uniform bank at the optimal slope has distance at most 3,000, since its uniform distance is divisible by 40. These two bounds answer different questions; no attempt is made here to close the unrestricted gap from 360 to 3,000.
