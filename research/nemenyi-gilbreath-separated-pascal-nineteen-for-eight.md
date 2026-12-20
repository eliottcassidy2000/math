# Nineteen separated Pascal pools buy eight units of distance

In the original twelve-input Pascal plateau require every pool to lie entirely inside raw positions 1–4 or 9–12, with rereads allowed. Let B(d) be the fewest fixed pools giving every lower-weight alternative at least d disagreements with the four-toggle reference.

**B(8k)=19k for every positive k.** For all d, B(d) lies between ceil(19d/8) and that bound plus one. Equality with the lower bound holds when d mod 8 is 0, 3, 4, 6 or 7. The displayed banks give upper bounds 4, 6, 8, 10, 13, 15, 17, 19 at d=1 through 8.

The lower bound is a weighted count. Nine projected bad signatures have total weight 19. Every legal pool detects weight at most 8. To give every bad signature distance d therefore costs at least ceil(19d/8). A nineteen-pool bank hits every bad signature at least eight times. Concatenate copies of this bank and append the one for the residual distance. The replay verifies both certificates against the original lower-triangular Pascal map applied to the displacement, then takes the parity against the raw query. The mask 2048 is raw site 12.

The [feedback lemma](https://github.com/eliottcassidy2000/math/blob/7b98f0154f5054bf4a8cc68606a7307f50390a1a/research/hadamard-gilbreath-pascal-pooled-adaptive-exact-griesmer.md) gives adaptive cost B(t+1)+t+e with t wrong reports, e erasures, and rereads allowed. For instance the separated-window budget is **13+e** at three lies and **26+e** at seven lies. The limiting cost per lie is **27/8**. This result neither requires nor establishes distinct-mask strategies, prime adjacency, or the infinite conjecture.

```js
const w=x=>x?1+w(x&(x-1)):0,g=2062;
const P=x=>{let y=0;for(let i=0;i<12;i++)for(let j=0;j<=i;j++)if((i&j)===j&&(x>>j&1))y^=1<<i;return y;};
const d=[...new Set(Array.from({length:4096},(_,x)=>x).filter(x=>w(x)<=3).map(x=>P(x^g)&3855))].sort((a,b)=>a-b);
const Q=Array.from({length:15},(_,i)=>i+1).flatMap(x=>[x,x<<8]);

const W=[[2,2],[3078,2],[4,2],[1036,2],[8,2],[522,1],[2570,1],[14,2],[2048,5]];
const weight=q=>W.reduce((s,[x,v])=>s+v*(w(q&x)&1),0);
if(d.length!==93||d.includes(0)||P(2048)!==2048||
 W.some(([x])=>!d.includes(x))||W.reduce((a,[x,v])=>a+v,0)!==19||
 Q.some(q=>weight(q)>8))throw Error("dual");
const B=[[],[768,11,3584,5],[3584,10,2048,5,768,14],[2,5,8,14,15,2048,2816,3328],[2,4,8,14,15,15,2048,2816,3328,3584],[14,3,3584,11,15,9,2816,6,2048,2816,3328,4,12],[3,11,2048,2560,2816,6,3328,14,15,12,8,3840,5,15,2816],[9,2560,14,15,3328,14,11,3840,3,4,3584,2816,2048,3072,6,12,15],[2,5,7,2048,2048,9,11,2816,2816,12,3072,3072,14,15,15,15,15,3840,3840]];
for(let k=1;k<=8;k++)
 if(B[k].length!==[0,4,6,8,10,13,15,17,19][k]||
    B[k].some(q=>!Q.includes(q))||
    d.some(x=>B[k].reduce((s,q)=>s+(w(q&x)&1),0)<k))throw Error(k);
```
