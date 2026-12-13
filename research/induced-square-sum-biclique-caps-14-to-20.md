# Exact induced square-sum biclique caps for 14 through 20 leaves

Starting from the [three-factor-window atlas card](https://github.com/eliottcassidy2000/abstract-structures/blob/ac0aebbe4972239579ae2406ff1ad75cf77dd78b/abstract-concepts/gauss-three-factor-windows-ordered-square-bicliques.md) and its [cap census through 13 leaves](https://github.com/eliottcassidy2000/math/blob/c4d147477fa9d7df381505aef726bfdac06e6624/research/gauss_ordered_rainbow_square_sum_bicliques_20261213.md), shrink the active cap immediately whenever a smaller witness is found. The following are exact **ordinary induced** caps, with no extra prescribed rank order, rainbow constraint, or local margin.

| leaves | smallest cap | hubs |
|---:|---:|:---|
| 14 | 39084 | 120, 10200 |
| 15 | 53821 | 3, 20163 |
| 16 | 68641 | 3, 20163 |
| 17 | 89398 | 3, 20163 |
| 18 | 103038 | 3, 20163 |
| 19 | 119713 | 3, 20163 |
| 20 | 166461 | 3, 20163 |

The witness with hubs (3,20163) attains the minimum for each 15 through 20 by retaining the initial segment of one leaf list:
    
    1,286,573,1153,3246,4486,6081,7393,10813,11878,19041,23101,34593,47958,53821,68641,89398,103038,119713,166461

This is nesting of a concrete minimizer, not a claim of uniqueness or persistence above 20.

**Replay.** For each hub difference list all possibilities u² from v²−u²=d, in ascending order, then translate by the smaller hub. The only remaining exclusion is a square on the hub pair or within the chosen leaf set. Any witness below the running bound appears in this enumeration, since its larger root square is at most 2N−1. Sorted leaves justify stopping when a candidate reaches the bound. Prefix feasibility is monotone, so the search prunes any prefix containing a square leaf-leaf sum.
    
```js
const scan=(N,K)=>{const pairs=Array.from({length:N},()=>[]), sq=new Uint8Array(2*N+1),m=Math.floor(Math.sqrt(2*N-1));for(let v=1;v<=m;v++){sq[v*v]=1;for(let u=v-1;u>=2;u--){let d=v*v-u*u;if(d>=N)break;pairs[d].push(u*u);}}let W=[],best=N+1;let cand=0;for(let d=1;d<N;d++){const l=pairs[d];if(l.length<K)continue;for(let a=1;a+d<best;a++){let b=a+d;if(sq[a+b])continue;const z=l.filter(x=>x>a&&x<a+best&&x!==a+a&&x!==a+b).map(x=>x-a);if(z.length<K)continue;cand++;let p=[];function go(j){const need=K-p.length;for(let i=j;i<=z.length-need&&z[i]<best;i++){if(p.some(x=>sq[x+z[i]]))continue;p.push(z[i]);if(need===1){best=Math.max(b,z[i]);W=[a,b,...p];p.pop();break;}go(i+1);p.pop();}}go(0);}}return {N,K,best,W,cand};};
const best=Array.from({length:7},(_,i)=>scan(120000+100000*(i===6),14+i));
if(best.map(r=>r.best).join()!=='39084,53821,68641,89398,103038,119713,166461')throw Error('minimum');
for(const r of best){
 const [a,b,...z]=r.W,q=x=>Number.isInteger(Math.sqrt(x));
 if(q(a+b)||new Set(r.W).size!==r.W.length||z.length!==r.K||Math.max(...r.W)!==r.best||
  z.some((x,i)=>!q(a+x)||!q(b+x)||z.slice(0,i).some(y=>q(x+y))))throw Error('witness');
}
```
