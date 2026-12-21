# Three sharp punctures of the distance-2240 row-155 bank

Puncturing [the exact 4,256-distinct-balanced-read uniform bank](https://github.com/eliottcassidy2000/abstract-structures/blob/6547c6744d9d82f5150cbc3f8ef216d1674f8d92/concepts/marked-path-jet-comparison/gilbreath-row155-exact-2240-simple-uniform-bank.md) gives the exact minimum-length figures **4252, 4253, 4255** at distances **2237, 2238, 2239**, respectively. Together with [the +1/+2 repair](https://github.com/eliottcassidy2000/math/blob/be255172a60cebad40f9d4d3c97ee854f207aefb/research/heraclitus-gilbreath-row155-exact-2241-and-2242-distinct-reads.md), all six distances 2237 through 2242 have exact read budgets, without having to decompose the exact bank into 56 periods.

For distance 2239 delete one cut. To reach 2238 delete the zero-XOR triple 127, 1966, 2001; its restriction to each pair has even weight at most two. Delete one further cut to reach 2237. The lower bound for even distance is the ordinary pair-count bound ceil(19d/10). For odd d, at least 90 pairs of the twenty labeled output words must agree in weight parity, so at least 90 pairs have distance at least d+1; the lower bound becomes ceil((19d+9)/10). Neither bound requires distinctness or balance.

A second disjoint zero-XOR triple, 190, 1871, 2033, gives 4250 distinct balanced reads at distance 2236, and deleting one more gives 4249 reads at distance at least 2235. The corresponding lower bounds are 4249 and 4248: each interval still has one unresolved read. The [general seven-puncture obstruction](https://github.com/eliottcassidy2000/math/blob/d8249ff2c99207d3ded0cb021a990fc7c5e8f3e9/research/euclid-gilbreath-row155-seven-puncture-rank-obstruction.md) precludes the 4249 target at 2236 by puncturing a uniform bank alone, so any improvement needs to change some cuts. No prime renewal is asserted.

Replay with `packed` set to the hex literal in the source.

```js
const C=[0,1,2,4,8,14,16,32,64,96,128,256,512,1024,1216,2048,4096,8192,16384,16400], X=[127,1966,2001], Y=[190,1871,2033];
const M=[...packed.replace(/\s/g,"").matchAll(/.{4}/g)].map(x=>parseInt(x[0],16));
const p=x=>{let b=0;for(;x;x&=x-1)b^=1;return b;};
const S=new Set(M),t=M.find(m=>!X.includes(m));
if(M.length!==4256||S.size!==4256||M.some(m=>C.reduce((n,x)=>n+p(x&m),0)!==10)
||new Set([...X,...Y]).size!==6||[...X,...Y].some(m=>!S.has(m))||
X.reduce((s,m)=>s^m,0)||Y.reduce((s,m)=>s^m,0))throw Error("inventory");
for(const [Z,d] of [[[],2240],[[t],2239],[X,2238],[[...X,t],2237],[[...X,...Y],2236]]){
 const B=M.filter(m=>!Z.includes(m));let low=1e9;
 for(let i=0;i<C.length;i++)for(let j=0;j<i;j++)
   low=Math.min(low,B.reduce((s,m)=>s+p((C[i]^C[j])&m),0));
 if(low!==d||B.length!==4256-Z.length)throw Error("puncture");
}
```
