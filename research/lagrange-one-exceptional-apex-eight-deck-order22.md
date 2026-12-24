# A single exceptional apex gives a strong 22-vertex eight-deck collision

This fills order 22 in the [strong-padding question](https://github.com/eliottcassidy2000/each-problem/commit/4e3a95334390d44bb1d2e6c870e605b9251b0a0b), without adding a new block. The original [21-vertex pair](https://github.com/eliottcassidy2000/math/commit/78df072cac6edbb481920488bc51995750cb3c48) uses Paley(7) with triple fibers in order 0,…,6; cyclic marks are U={0,1,3} and W={0,1,2}. In both boards let v be the source of the transitive triple in fiber 4 (label 12 when labels are 0,…,20). Attach one vertex x with x→every old vertex except v, and v→x.

Both parents are strong. Each new board remains strong since every old vertex reaches v in the old board and x reaches every old vertex other than v. The full eight-deck stays equal, and the four-triangle term in the twelfth trace is larger in U by **648**: the gap remains nonzero and in fact doubles from 324. This does **not** keep its original magnitude. Together with the two-vertex padding, there is a strong eight-deck/fourth-correction separation at every order at least 21.

## Why the deck stays equal

Without x, use the parent eight-deck equality. Cards with x but not v see x as a uniform source, so their aggregate can be obtained from all uniform-source-extension cards by treating cards with x and v separately. The same argument below shows that both the real and the uniform-source contributions from the cards with x and v agree, hence the uniform-source subtraction for the cards lacking v is legal.

Consider selecting x and the fixed old vertex v. One changed module contributes a mark only when all its three sites are selected. The unmarked reference tournament (all transitive fibers) has the root stabilizer of 4: an affine action fixes fiber 4 pointwise and is separately transitive on the out- and in-neighbor sets of 4 in Paley(7). Both U and W have one marked out-neighbor and two marked in-neighbors of 4. Consequently their degree-one mark contributions agree for every intrinsic card type, with either actual or uniform-source apex orientation.

A card containing x,v and depending on two changed modules must use exactly eight sites: x,v and the two complete triples. Therefore its deck contribution depends only on the rooted quotient isomorphism type of 4 with an unordered pair of marked sites. In each marking the three such pairs give: both sites beat 4; a split pair forming a directed triangle with 4; a split pair forming a transitive triple with 4. In either split type there is just one rooted isomorphism class. Degree three in the marks is impossible under the size cap. The reference words at every type thus agree after the single- and double-mark differences, as required.

## The coefficient calculation

Every new directed triangle is (x,u,v) on one old in-neighbor u of v. They intersect at x and v, so a disjoint packing can contain at most one of them. Write d_k(T) for the unordered disjoint directed-triangle packing count, with d_0=1. Then

    d_k(T+x) = d_k(T) + sum_(u→v) d_(k−1)(T−{u,v}).

The old d_4 difference U−W is −27, since their r≤3 logarithm terms agree by the eight-deck and the fourth logarithm difference is +27. Likewise the new boards have equal lower logarithm terms by their matched eight-deck (up to r=3, all connected packets have support ≤7). Compute the residual d₃ values in the sum over u. The in-neighbor fibers of 4 are 0,2,3; v has no incoming edges within its own triple. Every u in any given in-neighbor triple has the same residual count, even in a transitive fiber, because removing a single site leaves the unique directed edge.

| Fiber of u | W residual d₃ | U residual d₃ |
|---:|---:|---:|
| 0 | 616275 | 616248 |
| 2 | 615981 | 622009 |
| 3 | 622000 | 615990 |
| 3 × sum | 5562768 | 5562741 |

The new contribution has difference −27, hence the new d₄ difference is −54. The log gap is +54, and multiplication by 12 gives 648. In contrast, reversing all the new arcs gives the opposite residual difference, +27, and cancels the fourth-order gap. This is an actual positional distinction, not an invariant of the apex's near-source/near-sink vocabulary alone.

Three archive lenses: [source padding](https://github.com/eliottcassidy2000/math/commit/f222bb745fc93a3a421032c3a88b43aeed984e76), [physical onset of disjoint pairs](https://github.com/eliottcassidy2000/math/commit/b66eb408775ab49f6558e8fd25e759adc8978a81), [local skein differences](https://github.com/eliottcassidy2000/math/commit/f885be23e3208889225750f5d63a07d563517f76). [Shannon's one-apex extremal proof](https://github.com/eliottcassidy2000/each-problem/commit/76ee8e612ec5a80acd146fc9e5752c827869130c) likewise uses literal apex orientation, but here the protected observable is the deck plus a single higher-order trace term.

```javascript
console.log((()=>{
const base=(i,j)=>[1,2,4].includes((j-i+7)%7);const n=21;
const one=(marks,root,pos)=>{const M=new Set(marks),A=(i,j)=>{const r=Math.floor(i/3),s=Math.floor(j/3);return r===s?(M.has(r)?(j-i+3)%3===1:i<j):base(r,s);}, T=[];for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)for(let k=j+1;k<n;k++)if(A(i,j)===A(j,k)&&A(i,j)===A(k,i))T.push(1<<i|1<<j|1<<k);
const v=3*root+pos;let sum=0,rows=[];
for(let u=0;u<n;u++)if(u!==v&&A(u,v)){const L=T.filter(c=>!(c&(1<<u|1<<v)));let d=0;for(let i=0;i<L.length;i++)for(let j=0;j<i;j++)if(!(L[i]&L[j])){const w=L[i]|L[j];for(let k=0;k<j;k++)if(!(w&L[k]))d++;}sum+=d;rows.push([u,d]);}
return {marks,root,pos,v,sum,rows};};
return [[0,1,2],[0,1,3]].map((M,i)=>[0,1,2].map(p=>one(M,4,p)));
})());
```
