# A punctured crown with any smaller set has at most 79 rows

Strengthen the [mixed twelve-point cap of 84](https://github.com/eliottcassidy2000/math/blob/e30b225d409d9f5f478837b54b78a830aebb4807/research/gilbreath-crown-punctured-mixed-five-set-cap-84.md): if there is **any** set of size below five, the cap drops to **79**. In particular all families of size 80 through 84 under that cap are pure five-set packings. Attainment at 79 with mixed sizes is not asserted.

In a thirteen-coordinate crown this implies two conditional cuts. At a name occurring in any low row of size at most five, **at most 79 low rows contain the name**. At a name omitted by any high row of size at least eight, **at most 79 high rows omit the name**. Puncture the corresponding family, after complementing on the high shore. This refines the named-coordinate test but does not by itself lower the unrestricted crown bracket.

## Three caps on a pair

Write d(u,v) for the number of five-sets through a marked pair. In general d≤13, by removing the pair and packing triples on ten points. Fix a four-set Q in the family. Then
```
d(u,v) ≤ 8    if both names belong to Q;
d(u,v) ≤ 12   if exactly one name belongs to Q;
d(u,v) ≤ 13   otherwise.
```
The internal cap follows from packing triples on the eight points outside Q. For a crossing pair u∈Q, v∉Q, there are three points of Q left in the residual ten-point space. For any such point z, the residual triples containing z correspond to five-sets containing u,v,z. Their two remaining points must be outside Q and distinct as pairs, and disjoint between different rows. So each of these three points has residual degree at most floor(7/2)=3. The other seven points have degree at most four by the ordinary triple-packing bound. The combined degree is at most 37, which allows at most twelve triples, not thirteen.

Sum the pair bounds through a point and divide by four. A point inside Q is in at most 30 five-sets and an outside point in at most 34. Thus one four-set bounds the total number f of five-sets by floor((4·30+8·34)/5)=78. With two four-sets, take the tighter pair cap from the two markings before summing. According as their intersection size is 0,1,2, the bounds on f are respectively 74,75,76. These three small counts are replayed below.

For a marked triple, any pair contained in it is unavailable to five-sets. For a crossing pair, neither of the two other marked points may occur in a residual triple, so there are only eight points for that packing and the pair cap is 8. Thus the point caps are 18 inside the triple and 32 outside. This gives f≤floor((3·18+9·32)/5)=68.

## Exclude a mixed 80 rows

Let (f,g,h,i) count sizes 5,4,3,2; sizes zero and one cannot coexist with another row. The source pair tariff gives 28g+145h+15i≤290, relative to the baseline 50·80. If i>0, every other row is disjoint from the marked two-set. Its twenty crossing pairs then have zero charge, dropping the available total below 50·80. Thus i=0.

If h≥1, the tariff implies f≥73 (h=1 gives g≤5, h=2 gives g=0), but the triple cap gives f≤68. If h=0 and g=1, the four-set cap gives f≤78 instead of 79. If g=2 or 3, the two-four-set cap gives f≤76 instead of at least 77.

For g≥4, the tariff gives g≤10. A named pair in t four-sets has maximum five-set degree 13,8,4,1,0,0 for t=0,…,5, so its loss is at least 5t−2 binom(t,2). Each four-set marks six pairs; each pair of four-sets has at most one pair in common. Thus the aggregate loss is at least 30g−2 binom(g,2). Counting five-set incidences would require 10(80−g)≤858−30g+g(g−1), but this fails throughout g=4,…,10. Taking a subfamily containing a smaller set now excludes all larger mixed counts too.

## Replay of the small inequalities

```js
const Q=[0,1,2,3];
function cap(rows){
 let d=[];
 for(let x=0;x<12;x++){
  let s=0;
  for(let y=0;y<12;y++)if(x!==y)
   s+=Math.min(...rows.map(R=>[13,12,8][Number(R.includes(x))+Number(R.includes(y))]));
  d.push(Math.floor(s/4));
 }
 return Math.floor(d.reduce((a,b)=>a+b)/5);
}
if(cap([Q])!==78)throw Error("one four-set");
for(let r=0;r<=2;r++){
 const Z=Q.slice(0,r).concat(Array.from({length:4-r},(_,i)=>4+i));
 if(cap([Q,Z])!==74+r)throw Error("two four-sets");
}
for(let g=4;g<=10;g++)
 if(10*(80-g)<=858-30*g+g*(g-1))throw Error("incidence loss");
```

The gain comes from the three simultaneous degree caps in a **named crossing fiber**, not an average density. See the [named shadow deficiency atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/clean-shadow-deficiency-receiving-link-transfer.md), [Petersen shared-incidence example](https://github.com/eliottcassidy2000/abstract-structures/blob/c6283a8b5d1bd48d004a11cd99aa3d37d7994995/concepts/petersen-seam-observation/README.md), and [Ferrers ledger](https://github.com/eliottcassidy2000/abstract-structures/blob/e3fa749b88bbfe710eafd5b8d631ebcc8db8d575/concepts/marked-integral-lattice/ferrers-rectangle-extremal-newton-denominator.md). This is a finite compiler bound, not a property of the actual prime gaps.
