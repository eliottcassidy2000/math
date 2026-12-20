# A canonical QR residual and 14 pivot orbits at 23 lanes

The [24-lane bank](https://github.com/eliottcassidy2000/math/blob/25b866cb4d79d3077ca0d7ae834eede11db4844d/research/elliptic-four-erasures-24-second-piret-trade.md) survives four erasures. [Euler's trade check](https://github.com/eliottcassidy2000/math/blob/390dd4e34722256776a6bd62949ba7d5cc895de0/research/euler-elliptic-four-erasures-25-three-for-one-excluded.md) excludes 23 lanes along one related move family. Here is a canonical frame for the unrestricted 23-lane problem. It is a search reduction, not an exclusion.

By the [unrestricted lower bound](https://github.com/eliottcassidy2000/math/blob/07c18b66ddec92c9f70a6585ac7e99b520805eec/research/elliptic-nine-cm-four-erasure-unrestricted-23-bound.md), all named support weights at 23 are six or seven and at least six are seven; [Euler excludes exactly six](https://github.com/eliottcassidy2000/math/blob/2481862df4c20bb3a4f5ae0b456424c640fbedea/research/euler-elliptic-four-erasures-23-six-seven-rows-excluded.md). Pin a weight-seven row R. The outside projection is then a length-16 dimension-eight binary code of distance at least five. The classification of optimal binary codes gives a **unique** such code up to coordinate permutation ([Jaffe's classification](https://www.sciencedirect.com/science/article/pii/S0012365X99001351), and the explicit count at length 16 in [Li and Shi, Table A6](https://www.mdpi.com/2227-7390/13/15/2491)). Use the [shortened QR construction listed by Grassl](https://www.codetables.de/BKLC/BKLC.php?k=8&n=16&q=2), with a direct verified representative: multiply arbitrary degree-≤8 binary words by the cyclic generator 313 in bit notation, retain words with bit 16 zero, and discard that bit. It gives 256 distinct words and minimum distance five.

The maps j ↦ 16+t(j+1) mod 17 on the other 16 sites, for the eight t that preserve this code, supply sufficient pivot equivalence (only these displayed symmetries are needed). Their orbits of candidate outside words are:

    outside weight     orbit sizes                    minimum masks
    5                  8,8,8                          313,626,2504
    6                  8,8,8,8,8,4                    843,1686,2289,4578,4777,6744
    7                  8,8,8,8,8                      4315,5709,7009,13705,14018

The seven inside sites of R may independently be permuted, so their marks for a single new row are classified by cardinality. If there is a weight-six row, choose one as the second pivot: there are **nine** possibilities up to these equivalences, with inside weight one or zero respectively. If all nine weights are seven there are **fourteen**, with inside weight two, one or zero. After a prefix, permute only inside sites with identical membership signatures in the earlier named rows, as in the [exact 20-lane three-erasure replay](https://github.com/eliottcassidy2000/math/blob/e4edd45afd144a1d54dc6d1f30b4d9aff85b6770/research/elliptic-nine-cm-three-erasure-exact-twenty-lanes.md). This differs from the [13-point affine residual](https://github.com/eliottcassidy2000/math/blob/aac8360a36f047a2c9ec2b39ae6d79800b183c9e/research/hadamard-elliptic-nineteen-lane-weight-six-canonical-residual.md): the construction now uses a QR shortening and the pivot actions need not be transitive even within one outside weight.

An extra pruning budget: if m rows weigh seven, sum over all row pairs of the difference between their permitted overlap and actual overlap. It is at most C(m,2)−2m−3, i.e. **4,9,15** for m=7,8,9. Each unmet overlap can be spent only once. This retains a global degree constraint during the prefix search rather than after all rows are installed, just as the [named coverage surplus](https://github.com/eliottcassidy2000/math/blob/ebd931cf5b025270efe15b09f89a34444bd1d041/research/euler-elliptic-nineteen-lane-all-five-histograms.md) retained lane degrees before a completion check.

```js
const all=[0];for(let j=0;j<9;j++)all.push(...all.map(y=>y^(313<<j)));
const D=all.filter(x=>x<65536).sort((a,b)=>a-b), set=new Set(D);
const w=x=>{let n=0;for(;x;x&=x-1)n++;return n};
if(set.size!==256||Math.min(...D.slice(1).map(w))!==5)throw Error("QR residual");
const maps=[];
for(let t=1;t<17;t++){
 const P=Array.from({length:16},(_,j)=>(16+t*(j+1))%17);
 const act=x=>P.reduce((y,b,j)=>y|(((x>>j)&1)<<b),0);
 if(D.every(x=>set.has(act(x))))maps.push(act);
}
for(let d=5;d<=7;d++){
 const U=new Set(D.filter(x=>w(x)===d)), out=[];
 while(U.size){
  const x=U.values().next().value,O=new Set(maps.map(f=>f(x)));
  out.push([x,O.size]);for(const u of O)U.delete(u);
 }
 console.log(d,out);
}
```
