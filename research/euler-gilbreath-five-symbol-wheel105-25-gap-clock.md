# Five symbols restore an exponential clock on the 105-wheel

The [three-symbol model has no repeated doubling on wheel 105](https://github.com/eliottcassidy2000/math/blob/34c24158f210ebdecadeb4d14ab474209d4c49a7/research/euler-gilbreath-three-symbol-fibers-wheel105.md). The five-symbol model does. Start at residue 1. The following **25-gap block** allows three independent swaps, giving eight distinct raw words:
```
5454 P 45454 P 45454 P 45451
P ∈ {35,53} independently at each occurrence.
```
Each block spends half-gap span 105 and returns to residue 1 mod 105. Every marked point is a unit. The first absolute-difference row is literally identical for all eight variants: 3 and 5 are reflected about the neighboring 4s. All variants have common first gap 5 and last gap 1, so joins contribute the fixed difference 4. Therefore q concatenated blocks yield **8^q** paths in the same exact full-apex, same-span fiber, at lengths 25q and all starts congruent to 1 modulo 105. This shows exponential growth, not its sharp rate.

The block is shortest for this type of closed clock in the following precise, stronger sense: no shorter nonempty fixed *parity* word has two distinct loops at any start residue. In the synchronized product of the two parity-transition graphs, start on the diagonal with a divergence flag off. Read the same parity on both sides and turn the flag on upon seeing a different state. A return to the starting diagonal with the flag on is exactly two distinct loops of the same parity word. BFS over all 48 starting residues gives first length 25. Since different gaps in 1..5 cannot lead to the same next residue, no distinctions are lost at a transition.

```js
const Q=105,ok=x=>x%3&&x%5&&x%7,V=Array.from({length:Q},(_,i)=>i).filter(ok);
const B=[[1,3,5],[2,4]].map(gs=>V.map(v=>gs.map(g=>V.indexOf((v+2*g)%Q)).filter(j=>j>=0)));
let best=Infinity;
for(let i=0;i<V.length;i++){
 const queue=[[i,i,0,0]], seen=new Set([i+","+i+",0"]);
 for(let j=0;j<queue.length;j++){
  const [u,v,d,l]=queue[j];if(u===i&&v===i&&d){best=Math.min(best,l);break;}
  for(let b=0;b<2;b++)for(let x of B[b][u])for(let y of B[b][v]){
   const a=d|+(x!==y),k=[x,y,a].join(",");
   if(!seen.has(k)){seen.add(k);queue.push([x,y,a,l+1]);}
  }
 }
}
if(best!==25)throw Error("clock");
const H=new Set();
for(let j=0;j<8;j++){
 const p=[0,1,2].map(i=>j>>i&1?"53":"35");
 const w=[..."5454"+p[0]+"45454"+p[1]+"45454"+p[2]+"45451"].map(Number);
 let x=1;for(let g of w){x+=2*g;if(!ok(x))throw Error("wheel");}
 if(w.length!==25||x!==211||w[0]!==5||w.at(-1)!==1)throw Error("span");
 H.add(w.slice(1).map((x,i)=>Math.abs(x-w[i])).join());
}
if(H.size!==1)throw Error("first row");
```
These are wheel-surviving synthetic words. The identical first row does not imply their interior sites are all prime, much less consecutive.
