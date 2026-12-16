# A demand-aware rail repair costs at most twelve extra centers on endpoint-pure banks

The [18-center endpoint argument](https://github.com/eliottcassidy2000/math/blob/c5b45a4a593a5080390cb49fcd757d7238e68c48/research/collatz-widened-center-reflection-eighteen-boundary-centers.md) buys every destination endpoint center. For an **endpoint-pure source bank**, the overhead is at most twelve: a used boundary center may not carry an interior read elsewhere. More generally the overhead is at most min(18,12+g), where g is the number of mixed source centers. This compares mask counts and not raw baselines.

At a phase order the simultaneous strip indices from large to small. If the first r sites form set S_r, the left endpoint of the r-th strip reads S_r; its right endpoint reads S_(r−1), with the empty set not used. This supplies a fixed set of available nonzero endpoint masks at each of the 18 named boundary centers, the same in signed coordinates on both rails. No two distinct endpoints on the same side coalesce.

Let A be the set of source centers from which at least one *endpoint product* was selected. Reflect every selected interior product as usual. This uses at most n centers, but some of the centers in A may also have reflected interior products at other phases, so do not subtract |A| blindly. To achieve the bound, partition A as F plus G, where F has no selected interior products, G has at least one. The endpoint neighbors of A may number up to 18, and `|neighbors(A)|−|A|≤12` by the replay. The mixed centers are exactly where the twelve-center argument cannot credit an old center. Thus the general bound remains 18.

Proof of the asserted bounds: keep the reflected interiors, costing at most n−|F|. Buy all destination endpoint centers offering any mask appearing at an A center. This covers every requested endpoint count, since the original reflection proof shows equality of the total endpoint stock at each mask, and all its destination suppliers have now been bought. Their number is at most |A|+12 as well as 18. Hence the total is at most n+12+|G| or n+18. Reverse the roles for a bank in the opposite direction. There is no assumption that the two raw baselines match.

## Replay: 18 endpoint centers and exact mask-neighborhood expansion 12

```js
const Z=[[1,1],[21,11],[26,11],[27,22],[126,121],[156,121],[216,121],[336,121],[16,11],[36,11]];
const E=new Map(),right=Array(10).fill(null);
Z.forEach(([a,b],i)=>{for(let j=1;j<=30;j++){
 const phase=242*j*a/b;
 if(!Number.isInteger(phase))throw Error("nonintegral phase");
 if(phase>=31*242)continue;
 if(!E.has(phase))E.set(phase,[]);
 E.get(phase).push([i,j]);
}});

const P=Array(20).fill(0), masks=[];
const bit=m=>{let i=masks.indexOf(m);if(i===-1){i=masks.length;masks.push(m);}return 1<<i;};
for(const S of E.values()){
 S.sort((a,b)=>b[1]-a[1]);let m=0;
 for(const [i] of S){if(m)P[10+i]|=bit(m);m|=1<<i;P[i]|=bit(m);}
}
const L=P.filter(Boolean);if(L.length!==18||masks.length!==30)throw Error('palette');
const U=new Int32Array(1<<L.length),size=new Uint8Array(1<<L.length);let best=0;
for(let s=1;s<U.length;s++){
 const l=s&-s,t=s^l;U[s]=U[t]|L[31-Math.clz32(l)];size[s]=size[t]+1;
 let r=0;for(const a of L)if(a&U[s])r++;
 best=Math.max(best,r-size[s]);
}
if(best!==12)throw Error('overhead '+best);

```
