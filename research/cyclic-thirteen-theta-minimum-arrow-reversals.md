# Two arrow reversals restore the other marked theta supports

The [three optimal 16-position supports](https://github.com/eliottcassidy2000/math/commit/2ee792a49cb5cbdf2c487f45527e0e2f0da0eab2) give exact zero scores and simultaneous ternary and 13-adic lifts at any finite pair of precisions. [The zero-reversal test](https://github.com/eliottcassidy2000/math/commit/2d9b5525cb683a6b118e51a4140abebfa7c471be) distinguishes them. Now minimize the number of real arrow signs that must change, still retaining the same 16 physical positions, their marked mod-81 data, and zero row scores.

**Answer:** in 4+2, 5+1, 6+0 order, the exact minima are **2, 0, 2**. There are respectively 3, 1, 4 optimal sign patterns. These costs are the same for any finite pair of precisions extending the mod-81 ternary target and the original mod-13 target.

Let F be the support oriented in the desired final signs. An unflipped edited arc has strictly positive increment in its original orientation (the mod-81 mark is nonzero); a flipped arc has strictly positive increment in its new orientation. Consequently the signed increments of a successful lift form a strictly positive circulation on F. This requires every arc of F to lie in a directed cycle. Conversely, start from any balanced signed CRT lift on that support and add a large integral multiple of the combined modulus times a strictly positive circulation on F, obtained by summing cycles that cover its arcs. Then each weight has the desired sign, no off-support position moves, and every digit remains unchanged.

## Finite replay

Here are all optimal reversal sets, listed in the directions of their original arrows. To prove minimality one only needs to test zero, one, and two flips. For each tested set, compute reachability and verify that each arrow's head reaches its tail.

```js
const out=[{"E":[[4,0],[0,9],[10,0],[0,11],[1,4],[6,1],[1,9],[11,1],[2,5],[2,10],[2,11],[4,11],[10,5],[12,6],[11,9],[9,12]],"best":2,"W":[[[10,0],[2,5]],[[2,5],[2,11]],[[2,11],[10,5]]]},{"E":[[4,0],[0,8],[0,9],[10,0],[1,4],[6,1],[8,2],[2,10],[2,11],[6,4],[4,12],[12,6],[12,8],[11,9],[9,12],[12,10]],"best":0,"W":[[]]},{"E":[[2,0],[4,0],[0,9],[10,0],[3,1],[1,4],[6,1],[2,9],[2,10],[2,11],[3,6],[6,4],[10,4],[12,6],[11,9],[9,12]],"best":2,"W":[[[2,0],[3,1]],[[3,1],[2,9]],[[2,0],[3,6]],[[2,9],[3,6]]]}];
const data=out.map(({E})=>{
 function pass(F){
  const reach=Array.from({length:13},(_,i)=>1<<i);
  for(const [i,j] of F)reach[i]|=1<<j;
  for(let k=0;k<13;k++)for(let i=0;i<13;i++)if(reach[i]>>k&1)reach[i]|=reach[k];
  return F.every(([i,j])=>reach[j]>>i&1);
 }
 const cand=[[],...E.map((_,i)=>[i]),...E.flatMap((_,i)=>E.slice(i+1).map((_,j)=>[i,i+1+j]))];
 const good=cand.filter(S=>pass(E.map(([i,j],k)=>S.includes(k)?[j,i]:[i,j])));
 const best=good[0].length;
 return {best,W:good.filter(S=>S.length===best).map(S=>S.map(i=>E[i]))};
});
if(JSON.stringify(data)!==JSON.stringify(out.map(({best,W})=>({best,W}))))throw Error("minimum reversal census");
```

The positive real comparison model here allows weighted arrows. It does not construct an unweighted tournament with the same Schur ranks; the magnitudes, not just orientation, carry the congruence information.
