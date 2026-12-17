# Adaptive routing for the two heavy width-84 suffixes

In the [16-row routing census](https://github.com/eliottcassidy2000/math/blob/39f7dcde257d08364c852e55aee436742bfd5dba/research/collatz-width84-two-heavy-ternary-rows-sharp-suffix-bits.md), three **fixed** terminal bits identify the two rows needing a second ternary exponent digit. If the next bit can depend on the previous answer, the sharp worst case is **two reads**, even without the branch. Read bit 7 first (counting from the end, starting at 1). On 0, use bit 1; on 1, use bit 4. In both branches a second report of 0 means heavy. Each branch contains one heavy and at least one light row; no single fixed bit separates them. Bit 7 is the unique first read of a worst-case-two tree.

There are two notions of optimality. On all 16 rows with equal weight, allowing a deeper tree reduces the best total from 32 reads at depth two to **23**. The optimal first read for total cost is bit 18: its 1 side contains twelve light rows and finishes at once. With branch known for free the minimum total is **18**; with the exact odd count alone it is **17**; with both it is **12**. This is noiseless routing; the distinct [erasure/lie bounds](https://github.com/eliottcassidy2000/math/blob/d33f5dd6ea17c76ece3f039ba59a6b973c6b6f43/research/collatz-width84-heavy-row-erasure-and-lie-guards.md) do not follow from it.

On all 2,335 coarse survivors the heavy row with a light twin still cannot be routed without branch, even with exact odd count. But once the branch is supplied each has one heavy row. A branch-specific schedule then needs only **five** bits in the worst case, versus eight for one fixed mask shared between branches. One pair of optimal branch-specific masks is {1,7,14,16,18} and {1,4,12,13,17}. Exact odd count does not reduce five even within each branch. To prove the lower bound, the bits on the actual heavy word's path, even for an adaptive tree, must hit every heavy–light XOR in the known branch and count. When there is one heavy item, such a mask also gives an optimal depth by immediately stopping at any mismatch.

This is analogous to the [branch-specific width-83 gate order](https://github.com/eliottcassidy2000/math/blob/49c24592d3d938bcded6680aff7c865a33fa0720/research/collatz-width83-exact-route-partitions-and-bit-price-frontier.md), but this time a genuine collision makes the odd count alone insufficient before the final-stage filter. The tree routes proof work already certified elsewhere; it does not add or exclude a Collatz join.

## Replay

Use the [short-ternary replay](https://github.com/eliottcassidy2000/math/blob/a1e2e7f5ff0aafd6846a6a95c3b8261658d6008d/research/collatz-width84-two-depth66-subtrees-two-ternary-exponent-digits.md) to generate its `rows` and `res`, then run:

```js
const selected=res.map(x=>[x[0],parseInt(x[1],2),x[2]]);
const coarse=rows.map(x=>[x.i,parseInt(x.t[4].slice(-18),2),x.t[2]]);
const H=new Set(res.filter(x=>x[3][0][0].length===3).map(x=>x[0]+":"+parseInt(x[1],2)));
const out=((small,rows,pos)=>{
const pop=x=>{let n=0;for(;x;x&=x-1)n++;return n;};
const isHeavy=([b,w])=>pos.has(b+":"+w);
function tiny(rows){
 let full=(1<<rows.length)-1,heavy=0,m=Array(18).fill(0);
 for(let i=0;i<rows.length;i++){if(isHeavy(rows[i]))heavy|=1<<i;for(let j=0;j<18;j++)if(rows[i][1]>>j&1)m[j]|=1<<i;}
 const memo=new Map();
 function f(a){
 if(!(a&heavy)||!(a&(full^heavy)))return [0,0,[],[]];
 if(memo.has(a))return memo.get(a);
 let D=100,C=10000,df=[],cf=[];
 for(let j=0;j<18;j++){const v=a&m[j];if(!v||v===a)continue;
 const x=f(v),y=f(a^v),d=1+Math.max(x[0],y[0]),c=pop(a)+x[1]+y[1];
 if(d<D){D=d;df=[];}if(d===D)df.push(j+1);
 if(c<C){C=c;cf=[];}if(c===C)cf.push(j+1);}
 const z=[D,C,df,cf];memo.set(a,z);return z;
 }
 return f(full);
}
function heavyPath(rows,p,lab){
 const S=[...new Set(rows.filter(q=>!isHeavy(q)&&lab(q)===lab(p)).map(q=>p[1]^q[1]))].sort((a,b)=>pop(a)-pop(b));
 if(S.includes(0))return [null,null];
 const mins=[];for(const x of S)if(!mins.some(y=>(y&x)===y))mins.push(x);
 let best=19,N=0,one=0;
 for(let m=0;m<1<<18;m++){const z=pop(m);if(z>best||!mins.every(v=>m&v))continue;if(z<best){best=z;N=0;one=m;}N++;}
 return [best,N,Array.from({length:18},(_,i)=>i+1).filter(i=>one>>(i-1)&1)];
}
const out=[];
for(const lab of [x=>0,x=>x[0],x=>x[2],x=>x[0]+":"+x[2],x=>x[2]%2,x=>x[0]+":"+x[2]%2]){
 const groups=new Map();
 for(const a of small){const id=lab(a);if(!groups.has(id))groups.set(id,[]);groups.get(id).push(a);}
 const r=[...groups.values()].map(tiny);
 out.push({small:[Math.max(...r.map(x=>x[0])),r.reduce((s,x)=>s+x[1],0),r.filter(x=>x[0])],large:rows.filter(isHeavy).map(p=>heavyPath(rows,p,lab))});
}
return out;
})(selected,coarse,H);
if(String(out.map(x=>x.small[1]))!=="23,18,17,12,18,13")throw Error("cost");
if(out[0].small[0]!==2||String(out[0].small[2][0][2])!=="7")throw Error("depth");
if(String(out[1].large.map(x=>x[0]))!=="5,5"||String(out[3].large.map(x=>x[0]))!=="5,5")throw Error("coarse");
```
