# The sixteen-coordinate senary branch needs fourteen balanced rows

In the [heavy-cut bounds](https://github.com/eliottcassidy2000/math/blob/e7c7a18dda45a18c068be1844b3eb931bc5da87b/research/rainbow-senary-unrestricted-sixteen-balanced-and-heavy-cut-bounds.md) a putative cover has b balanced matchings and a heaviest cut crossed by h of them. Let a of the other balanced matchings have one internal edge on each shore; let g=b−h−a be the number with at least two. All transversals of the g matchings lie in the two middle shells. The shells contain 425 cuts. The capacities for the balanced types are 25, 28 and 32, respectively, with at most 24 for an unbalanced row. So the total repeat budget in those shells is E=384+8b−7h−4a−425.

Every pair involving at least one of the g marked matchings must intersect in the middle shells. Their count is K=g(2b−g−1)/2. A cut with balanced multiplicity r can account for at most binom(r,2)≤h(r−1)/2 of these pairs on r−1 units of repeat budget. Consequently E≥ceil(2K/h); if g>0, also E≥b−1 by looking at one marked matching. Testing these inequalities for 0≤a≤b−h leaves:

    (b,h) = (13,6): a=0;   (13,7): none;
            (14,6): a=0,1,2; (14,7): a=0,1; (14,8): none.

At (13,6,0) the repeat budget is 21 and K=63. Equality is necessary in K≤hE/2, so every positively charged cut has exactly six balanced matchings and uses exactly five duplicate incidences. All repeat budget is already charged, yet 21 is not a multiple of five. This eliminates the last case with thirteen balanced rows. In the fourteen-row case the heaviest cut has at most seven balanced matchings. The unrestricted minimum width itself is not resolved.

The integer table can be checked directly:
```js
const ans=[];
for(const [b,h] of [[13,6],[13,7],[14,6],[14,7],[14,8]]){
 const A=[];for(let a=0;a<=b-h;a++){
  const g=b-h-a,E=384+8*b-7*h-4*a-425;
  if(E>=Math.max(g?b-1:0,Math.ceil(g*(2*b-g-1)/h)))A.push(a);
 }
 ans.push(A);
}
if(JSON.stringify(ans)!=="[[0],[],[0,1,2],[0,1],[]]")throw Error("shell arithmetic");
```
