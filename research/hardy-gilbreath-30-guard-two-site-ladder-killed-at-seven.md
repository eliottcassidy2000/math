# The span-683 guard has a two-site ladder that dies at seven

Anchor the edge (0,683) of [the independent 30-edge full-wheel construction](https://github.com/eliottcassidy2000/math/blob/c7bc72a24448bb3a486fd9500a8086de7cad39bc/research/hardy-gilbreath-rainbow-guard-thirty-and-palettes-through64.md), and allow a move to alter at most two other positions of its ordered vertex word. Match the scope of [Parmenides's span-1103 repair census](https://github.com/eliottcassidy2000/abstract-structures/blob/2dd79e9d076ae92a525454002bba77c5f3e74ff9/research/gilbreath-42-rainbow-guard-anchored-two-site-component.md): every intermediate placement must have distinct vertices, distinct prime edge lengths above half the span, and pass the declared wheel.

* On the wheel {3,5}, the reachable component has **eight placements and ten moves**. It is exactly the ladder P₄□K₂, with rails 0–2–4–6 and 1–3–5–7.
* Of those eight placements, **only the starting one survives modulo 7**. So the full-wheel placement is isolated even under a two-site move. This does not say the global span-683 solution set is connected, nor that a three-site move is impossible.

With the zero-based positions in the replay, the two first moves are 9,10 → 521,132 and 17,18 → 575,192. Both fill all seven residues and are inadmissible on the next wheel. At p=7 the base placement misses residue 3. This is a concrete example of a local graph repair and a later modulus veto being different pieces of information; the ladder is not a claim of a Moore partition or an actual prime occurrence.

## Exhaustion by changed edge labels

At span 683 the mod-3 and parity rules set the low shore to 0 mod 6 and the high shore to 5 mod 6, since the first edge is fixed. There are exactly thirty eligible primes in that residue class above half the span. The palette is therefore fixed. For a chosen pair of vertex positions the affected edge set has at most four members, and their new labels must be permutations of those freed from the previous placement. Integrate the signed differences around the circle, starting from zero displacement at the anchor. Require zero displacement at every unchanged vertex and a nonzero displacement at each chosen changed vertex. This exhausts the new placements before the collision and wheel checks. (If there is a single spare label, the same enumeration uses ordered samples from the freed labels plus that spare.) With a fixed palette, one-site moves always fail: switching the two consecutive labels of opposite sign would change the sum between the two fixed outer endpoints. The algorithm independently reproduces the earlier 42-case count of 12 placements and 17 moves when run on its original word and full wheel.

```js
function census(W,H,wheel,stop=100000){
 const P=[];for(let x=2;x<=H;x++)if(!P.some(p=>p*p<=x&&x%p===0))P.push(x);
 const n=W.length,ps=P.filter(p=>p>2&&p<=wheel),pool=P.filter(p=>2*p>H&&p%6===H%6);
 function moves(V){const D=V.map((x,i)=>Math.abs(x-V[(i+1)%n])),out=[];
 for(let i=2;i<n;i++)for(let j=i;j<n;j++){
  const E=[...new Set([i-1,i,j-1,j])].sort((a,b)=>a-b),old=new Set(D.filter((_,k)=>!E.includes(k))),A=pool.filter(q=>!old.has(q));
  const used=new Set(V.filter((_,k)=>k!==i&&k!==j));const Z=[];const U=V.slice();
  function fill(l,mask){
   if(l===E.length){
    let delta=0,pos=0;
    // D and Z are unsigned; the original shores fix the signs of changes.
    for(let t=0;t<n;t++){
     if(t===i||t===j){if(delta===0)return;U[t]=V[t]+delta;if(U[t]<=0||U[t]>=H||used.has(U[t])||(t%2===0?2*U[t]>H:2*U[t]<H))return;}
     else if(delta)return;
     if(pos<E.length&&E[pos]===t){delta+=(t%2?-1:1)*(Z[pos]-D[t]);pos++;}
    }
    if(delta||i!==j&&U[i]===U[j]||ps.some(p=>new Set(U.map(x=>x%p)).size===p))return;
    out.push(U.slice());return;
   }
   for(let k=0;k<A.length;k++)if(!(mask>>k&1)){Z[l]=A[k];fill(l+1,mask|1<<k);}
  }
  fill(0,0);
 }
 return out;
 }
 const Q=[W],I=new Map([[W.join(),0]]),edges=[];
 for(let i=0;i<Q.length;i++){if(Q.length>stop)throw Error("cap "+Q.length);
 for(const u of moves(Q[i])){const s=u.join();if(!I.has(s)){I.set(s,Q.length);Q.push(u);}
 const j=I.get(s);if(j>i)edges.push([i,j]);}}
 const dens=V=>P.filter(p=>p>2).reduce((z,p)=>z*BigInt(p-new Set(V.map(x=>x%p)).size),1n);
 let best=0;const values=Q.map(dens);for(let i=1;i<values.length;i++)if(values[i]>values[best])best=i;
 return {vertices:Q.length,graph:edges,edges:edges.length,firstMoves:edges.filter(([i])=>i===0).length,
      best:Q[best],rate:String(values[best]*100000n/values[0]),base:String(values[0]),mx:String(values[best]),Q};
 }
const W=[0,683,180,527,96,455,102,671,30,551,162,653,6,473,72,665,12,461,78,641,42,503,60,617,138,557,48,635,18,677];
const a=census(W,683,5), b=census(W,683,7);
const expect=[[0,1],[0,2],[1,3],[2,3],[2,4],[3,5],[4,5],[4,6],[5,7],[6,7]];
if(a.vertices!==8||b.vertices!==1||String(a.graph)!==String(expect)||
   a.Q.filter(V=>new Set(V.map(x=>x%7)).size<7).length!==1)
 throw Error("unexpected ladder");
```
