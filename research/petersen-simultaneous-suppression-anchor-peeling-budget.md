# Two simultaneous Petersen suppressions fit the three-distance method, but three do not

The [one-frame Petersen construction](https://github.com/eliottcassidy2000/math/blob/938d6e7f420afaf8b072d0ab77801532c83df73b/research/harborth-simultaneous-petersen-kuratowski-marked-integral-drawing.md) pays for one K3,3 exit alongside a pinned K5 contraction. How many such exits can use one relative three-neighbor insertion order?

Fix the five spokes and pin the outer pentagon as the K5 representatives, with its distances already rational. For each deleted vertex v, add all three shortcut edges from the K3,3 exit, keeping all original Petersen edges too. For a set of exits, this union encodes all requested lengths. Peel an unpinned vertex of remaining degree at most three, leaving the pins in place. Then reverse: the [three-center density result used in the earlier construction](https://link.springer.com/article/10.1007/s10711-025-01019-0) pays the demanded edges arbitrarily close to any generic target positions of the moving points. A common denominator pays them all at once. This implication concerns rational lengths and preserving an open set of geometric signs; it does not furnish a common crossing-minimal placement for extra exits.

Exact census: all ten singleton exit sets peel, exactly **20 of the 45** double exit sets peel, and **none of the 120** triple exit sets peel. By monotonicity no larger set peels. With two exits all ten pairs within the moving pentagon work, no pair within the pinned pentagon works, and ten of the 25 mixed pairs work. The greedy test is exact: deleting any eligible vertex can only lower remaining degrees, so it cannot spoil another valid order; if no vertex is eligible, no order exists. Since Petersen has girth five, the shortcut edges are distinct and are not original edges (two different middle vertices cannot give the same pair). The code below generates them directly.

```js
const E=[];
for(let i=0;i<5;i++)E.push([i,(i+1)%5],[5+i,5+(i+2)%5],[i,5+i]);
const V=Array.from({length:10},(_,i)=>i);
const N=V.map(i=>E.filter(e=>e.includes(i)).map(e=>e.find(x=>x!==i)));
const C=N.map((ns,v)=>ns.map(w=>N[w].filter(x=>x!==v)));
function peel(e){
 let a=new Set(V);
 while(a.size>5){
  const x=[...a].find(x=>x>=5&&e.filter(([y,z])=>(y===x&&a.has(z))||(z===x&&a.has(y))).length<=3);
  if(x===undefined)return false;
  a.delete(x);
 }
 return true;
}
const H=Array(11).fill(0),double=[0,0,0];
for(let s=0;s<1024;s++){
 const J=V.filter(i=>s>>i&1);
 if(peel([...E,...J.flatMap(i=>C[i])])){
  H[J.length]++;
  if(J.length===2)double[J.filter(i=>i>=5).length]++;
 }
}
if(H.join()!=="1,10,20,0,0,0,0,0,0,0,0"||double.join()!=="0,10,10")throw Error([H,double]);
```

This is a limitation of the *combined-constraint three-center method*, not an impossibility theorem for simultaneous integral drawings. To pass three exits by keeping this frame one needs a different insertion order that changes the anchors, or a placement step not covered by the at-most-three-neighbor rule.
