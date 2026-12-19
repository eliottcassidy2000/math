# A mod-4 tape leaves just two adaptive mod-8 reads on the 163-gap shape bank

2026-12-19. This follows the [fixed versus adaptive query distinction on the 32 longer templates](https://github.com/eliottcassidy2000/math/blob/0da99a918e0ff5d04023bfff29f3ae50bba169d4/research/euler-cap-twelve-noiseless-adaptive-pool-tradeoff.md), with the [new 2,646-shape bank](https://github.com/eliottcassidy2000/math/blob/15f77615da698f9ab47e943f65800dd86683032d/research/heraclitus-gilbreath-cap-twelve-163-gap-finite-exclusion.md). In this different experiment the entire noiseless mod-4 tape is already supplied. A probe upgrades one named site to mod 8, revealing one extra bit. The phase is the remaining high bit of the first site's residue modulo 8; its lower bits are already supplied by the tape. The output is the shape and, if unknown, its phase. These are candidate words, not an occurrence claim about prime windows.

| Starting phase | Minimum fixed upgrade bank | Minimum adaptive reads |
|---|---:|---:|
| Known | 71 | 2 |
| Unknown | 72 | 3 |

The tape has 1,934 classes: 1,298 singletons, 560 pairs and 76 triples. In the known-phase case the site differences of the within-class pairs force 71 sites individually, because each has a pair that differs only there in the full mod-8 tape. On those 71 sites the pair distances are: 680 at distance 1, 76 at distance 2, and 32 at distance 71. In particular the forced bank suffices and is unique at size 71. The adaptive upper bound just splits a class of size two or three using any differing coordinate, and splits the remaining pair if needed. The 76 triple classes force two reads.

If phase is unknown, both phases of a shape give complementary high-bit reports, after the known low-bit carries are removed. The 71 sites are still individually forced by same-phase competitors. Opposite phases of the 32 pairs at distance 71 coincide there, so 71 cannot suffice even for identifying shape alone. The start site, numbered 0, is not one of the forced upgrades; include it to determine the phase. Its read followed by the known-phase adaptive scheme costs at most three. There are six distinct shape-phase possibilities for every triple class, which forces three binary reads for the requested joint output. The reported adaptive upper bounds use only the corresponding optimal fixed banks.

**Replay.** Insert the following just after the construction of `T` in the linked 163-gap enumeration. The prime-start CRT is not needed for this observer calculation.
```js
const G=new Map();
for(const w of T.values()){
 const k=String.fromCharCode(...w.map(x=>x%4));
 if(!G.has(k))G.set(k,[]);G.get(k).push(w);
}
const sizes=[0,0,0,0],supports=[];
for(const g of G.values()){
 sizes[g.length]++;
 for(let i=0;i<g.length;i++)for(let j=i+1;j<g.length;j++)
  supports.push(g[i].flatMap((x,k)=>(x-g[j][k])%8?[k]:[]));
}
const forced=new Set(supports.filter(s=>s.length===1).flat());
const hist={};
for(const s of supports){const d=s.filter(i=>forced.has(i)).length;hist[d]=(hist[d]||0)+1;}
if(String(sizes)!=="0,1298,560,76"||forced.size!==71||forced.has(0)||
 JSON.stringify(hist)!=='{"1":680,"2":76,"71":32}')throw Error(JSON.stringify({sizes,hist}));

```
