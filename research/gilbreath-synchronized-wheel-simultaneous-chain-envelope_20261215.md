# Simultaneous same-parity chains raise the synchronized coverage toll

**PROVED for the hypothetical synchronized odd three-loss prime plateau.** The [single-chain certificate](https://github.com/eliottcassidy2000/math/blob/a24f663c2e9d41f837f3da111db5d6349a20bc24/research/gilbreath-synchronized-wheel-same-parity-chain-tariff_20261215.md) forces multiple turns through a wheel. A full visit must satisfy *all* the parity chains at a common starting phase. At W=15,015 this raises the excess above the one-per-pair quotient baseline from 37,529 to **39,471**; at W=255,255 it raises it from 638,129 to **757,398**. This uses full coverage but not equidistribution of counts.

In the integer displacement coordinate of the [contiguous envelope](https://github.com/eliottcassidy2000/math/blob/5a2ecf61d3922672db092f49dda857c82e363675/research/gilbreath-synchronized-prime-coverage-excess-envelope_20261215.md), unit positions are a translate of the units mod W (negation preserves that set). The envelope has integer span at most 2S+2, where S is cumulative excess in a pair-aligned chunk. Normalize away the translate, and let A be the envelope's initial coordinate. For a same-parity chain of k isolated units with first and last addresses a,b, at most one can be visited in each translated copy [a+jW,b+jW]: leaving a unit component moves forward by an odd step, while consecutive components within that chain cannot be joined at all by an odd step.

The first usable copy has index j≥ceil((A−b)/W). Seeing all k marked residues then forces the upper end of the envelope to reach at least
```
a + W·(ceil((A−b)/W)+k−1).
```
For every A, take the maximum over chains, then minimize the excess span over A mod W. This keeps a shared endpoint phase, rather than minimizing separately at each obstruction. That is the atlas's [marked path principle](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/marked-path-jet-comparison/README.md) in a finite arithmetic setting. For the numeric claims it suffices to keep maximum-size chains, all of size six. At 15,015 they are [5557,5573] and [9442,9458]; the minimum allowable span from the joint test is 78,944. At 255,255 there are 44 such chains, giving 1,514,798. These are exact minima of the necessary envelope test, not claimed realizable by a labeled prime block. Applying ceil((span−2)/2) gives both excess bounds.

**Standalone replay.**
```js
function gcd(a,b){return b?gcd(b,a%b):a;}
for(const [W,count,want] of [[15015,2,78944],[255255,44,1514798]]){
 const u=Array.from({length:W},(_,i)=>i).filter(i=>gcd(i,W)===1), N=u.length;
 const at=i=>u[(i%N+N)%N]+W*Math.floor(i/N);
 const edge=i=>at(i)-at(i-1)>1 && at(i+2)-at(i+1)>1 && (at(i+1)-at(i))%2===0;
 let chains=[];
 for(let i=0;i<N;i++)if(edge(i)&&!edge(i-1)){
   let j=i;while(edge(j))j++;
   chains.push([at(i),at(j),j-i+1]);
 }
 const k=Math.max(...chains.map(x=>x[2]));chains=chains.filter(x=>x[2]===k);
 if(k!==6||chains.length!==count)throw Error("chain count");
 let best=Infinity;
 for(let A=0;A<W;A++){
   let last=-Infinity;
   for(const [a,b,k] of chains)last=Math.max(last,a+W*(Math.ceil((A-b)/W)+k-1));
   best=Math.min(best,last-A);
 }
 if(best!==want)throw Error("span");
}
```
The charges add over disjoint sufficiently late full-visit chunks by the existing [prime-marker input](https://github.com/eliottcassidy2000/each-problem/blob/587e09ce7ba8485c05542ccdeae9fb0bc5de04a9/gilbreath/synchronized-pair-repair-covering-tariff.md). This does not supply explicit short-interval counts for the current numerical location fence and does not settle the general conjecture.
