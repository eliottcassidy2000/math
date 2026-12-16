# Exactly 2,808 cells are needed at the moving-root distance ceiling 540

Keep the 30-wrap affine layout and the full stable product stock on either rail, as in the [moving-root capacity theorem](https://github.com/eliottcassidy2000/math/blob/5266bc12de21947e80c24e2906e05a922ebadbe6/research/collatz-moving-root-finite-capacity-540-and-mask-shortage-surcharge.md). The *minimum length at distance 540 is 2,808 cells*, larger than the previous lower bound of 2,628.

Site 9 forces all 540 products whose masks contain bit 9. After pinning them, difference v has remaining demand (540-D_{\rm pinned}(v)). For the nine differences in the replay, take the stated integer weights. Each unpinned read contributes at most two units, except the seven marked masks where up to two additional units may be spent. Price each such exception with its full stock. The weighted demand minus those stock allowances is exactly 4,536, so there must be at least 2,268 unpinned reads. Add the forced 540 to get 2,808. This certificate includes the joint cut at 779; merely pricing the individual sites does not produce the same inequality.

The displayed integer bank attains the bound: all 1,023 differences have distance at least 540, and every mask count is within its stock. To turn it into literal products, select that many distinct affine products per mask and use the common-root CRT construction from the linked theorem. In particular, no two cells are counted by transposing the same product. This proves exactness on the stabilized moving-root layout, not the old fixed root (whose ceiling is 441), and not an optimum over other layouts.

## Integer certificate

```js
const stock=[[1,4920],[16,4392],[8,3252],[32,2976],[256,2208],[64,1296],[2,984],[4,648],[128,444],[512,96],[144,108],[520,144],[18,132],[80,144],[768,144],[36,216],[257,132],[10,108],[260,96],[72,60],[584,72],[3,132],[530,84],[96,156],[208,108],[5,132],[9,264],[48,252],[258,60],[386,132]], bank=[[512,96],[520,144],[768,144],[584,72],[530,84],[1,12],[8,24],[32,156],[256,36],[4,96],[128,192],[144,108],[18,84],[80,144],[36,216],[257,132],[10,108],[260,96],[72,60],[3,132],[96,156],[208,108],[5,132],[9,132],[48,12],[386,132]], dual=[[1,1],[2,1],[4,2],[8,1],[32,2],[64,2],[128,2],[256,1],[779,1]], capped=[36,260,72,96,208,5,386];
const p=x=>{x^=x>>8;x^=x>>4;x^=x>>2;x^=x>>1;return x&1;};
const forced=stock.filter(([a])=>a&512), demand=v=>540-forced.reduce((s,[a,n])=>s+n*p(a&v),0);
for(const [a,n] of bank)if(n>(stock.find(([b])=>a===b)?.[1]??0))throw Error("stock");
if(bank.reduce((s,[a,n])=>s+n,0)!==2808||Math.min(...Array.from({length:1023},(_,i)=>bank.reduce((s,[a,n])=>s+n*p(a&(i+1)),0)))!==540)throw Error("bank");
for(const [a,n] of stock.filter(([a])=>!(a&512)))if(dual.reduce((s,[v,w])=>s+w*p(a&v),0)>2+2*Number(capped.includes(a)))throw Error("dual charge");
const numerator=dual.reduce((s,[v,w])=>s+w*demand(v),0)-2*capped.reduce((s,a)=>s+stock.find(([b])=>a===b)[1],0);
if(numerator!==4536||forced.reduce((s,[a,n])=>s+n,0)!==540)throw Error("lower bound");
```
