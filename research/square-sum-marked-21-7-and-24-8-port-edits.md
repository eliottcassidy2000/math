# The marked pairs (21,7) and (24,8) do different jobs in the square-sum graph

Write Q_n for the graph on 1,…,n with an edge when two distinct labels sum to a square. Give each proposed extra edge its named endpoints, rather than treating n/3 as the entire datum. Both pairs have n=3k. Neither is an ordinary square edge: 21+7=28 and 24+8=32. Their effect on the spanning path problem is **opposite**:
- Q₂₁ still has no Hamilton path after adding 7–21.
- Q₂₄ with 8–24 added has exactly **three** undirected Hamilton paths. They are exactly the three paths of Q₂₃ with the common edge 8–1 replaced by 8–24–1.

The [earlier square-sum onset and 23-theta certificate](https://github.com/eliottcassidy2000/math/blob/b5b09a744ed4a02ee4768b15fcf8f325923ffc1a/05-knowledge/results/square_sum_23_theta_nested_f1_projective_gate_20261208.md) supplies the baseline. At n=15 a unique route is created by the 5-cycle repair. At n=16 and 17 new valid square edges feed just the endpoints (to 9 and 8, respectively), preserving the old interior. At n=23 the three different spines use the same marked 8–1 port; the perturbation at 24 can subdivide it without changing which spine was chosen.

## The obstructing and the usable ports

Without using the artificial 7–21 edge the n=21 case has no Hamilton path, as verified in the finite replay and prior onset census. If a path uses 7–21 it must also use 18–7 because vertex 18 is a leaf. This saturates vertex 7. Now vertex 2 can attach only to 14, and vertex 9 can attach only to 16. Both would have to be endpoints in addition to 18, impossible. The same host is nevertheless **one** extra edge away from a path: take the old n=23 route ending at 22, remove that endpoint and replace 2–23–13 by the marked edge 2–13. This gives a spanning path of Q₂₁ plus 2–13. Thus 7–21 fails because of port congestion, not because no one-edge repair exists.

At n=24 the added edge 8–24 and the genuine square edge 24–1 place 24 at a real common port. Replacing 8–1 therefore lifts all three Q₂₃ paths. The small complete replay checks there are no other paths, including ones attaching 24 to its other genuine neighbor 12. This is a case where a marked insertion preserves a whole family, unlike the blocked one at 7.

## Distinct from a knight tour or a prime cover

The [closed knight-tour ghost obstruction](https://github.com/eliottcassidy2000/math/blob/b5b09a744ed4a02ee4768b15fcf8f325923ffc1a/05-knowledge/results/nim39_fraction_dynamics_20261210/KNIGHT.md) similarly requires all components to connect through legitimate endpoints: a spanning path on each component is not enough if the same or inadmissible port is reused. Knight color alternation is an additional condition, not a square-sum identity. In the [disjoint prime-input staircase](https://github.com/eliottcassidy2000/math/commit/2d7234f15e815b0654e0cd92c7b6036cbac04573) the port condition is stricter still: two overlapping ancestor intervals must merge, whether or not their orange apex positions have different colors.

The ratio k/n=1/3 therefore does not predict the edit outcome. The integer labels and the surrounding forced edges have to survive any modular compression. This gives a direct counterexample to treating numerical ratios as a certificate of legal joins.

## Replay

```js
function routes(n,added){
 const adj=Array.from({length:n+1},(_,i)=>i?Array.from({length:n},(_,j)=>j+1)
   .filter(j=>j!==i&&(Number.isInteger(Math.sqrt(i+j))||
     (added&&Math.min(i,j)===added[0]&&Math.max(i,j)===added[1]))):[]);
 const out=[];
 function visit(path,used){
  if(path.length===n){out.push(path);return;}
  for(const v of adj[path.at(-1)])if(!(used&(1<<(v-1))))visit([...path,v],used|(1<<(v-1)));
 }
 visit([18],1<<17);
 return out;
}
const before=routes(23),after=routes(24,[8,24]), repaired21=routes(21,[2,13]);
if(before.length!==3||after.length!==3||routes(21).length||routes(24).length||
   routes(21,[7,21]).length||!repaired21.length)throw Error("counts");
const known=new Set(before.map(v=>v.join()));
for(const v of after){
 const j=v.indexOf(24);
 if(!([v[j-1],v[j+1]].sort((a,b)=>a-b).join()==="1,8")||
      !known.has(v.filter(x=>x!==24).join()))throw Error("not an insertion");
}
```
