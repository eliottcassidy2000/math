# The third ternary retirement layer has just two shapes

Continue the [solid-or-hexagon second layer](https://github.com/eliottcassidy2000/math/blob/14ab1806f9a8ad62e9bddb70fab6b3e6b6d520e8/research/heraclitus-erdos600-second-ternary-retirement-solid-or-hexagon.md). A legal retirement in the ternary Hamming host meets each coordinate line in 0, 2, or 3 sites. For d≥2 the third positive size is **k=7·2^(d−2)**. Up to relabeling, it has only:
1. Seven cells in a 3×3 square, with the two holes in different rows and columns, times a (d−2)-dimensional binary box.
2. For d≥3, a 14-cell three-dimensional board times a (d−3)-dimensional binary box. Two slices are binary squares B={0,1}² and C={1,2}²; the third is their symmetric difference B△C (an off-diagonal six-cycle up to relabeling).

The best net edge gain at this third size after cloning k survivors is, for d≥6,
```
(d/2+3/7) k + Σ_(0≤j<k) s₃(j).
```
Only the seven-cell type can attain it. The fourteen-cell type's own optimum for d≥7 is (d/2)k+Σ s₃, a loss of 3k/7 relative to the seven-cell type. This concerns the sparse host, not unrestricted Erdős #600.

## Why seven quarters is the next size

Any retirement larger than the binary box uses three slices in some coordinate. If all three slices have minimum size h=2^(d−1), the total is the second size 3h. Otherwise the already proved second bound in the slice says one slice has at least 3h/2, giving 7h/2 total. For d=2 the one-dimensional slice bound is just 3 versus 2. At equality take the larger slice A and the two minimal binary boxes B,C. The no-singleton rule is exactly
```
B△C ⊆ A ⊆ B∪C.
```
If B,C are equal, A cannot be larger. If their coordinate supports differ in j positions then their intersection has size h/2^j. For j≥3, B△C is bigger than 3h/2. For j=1, B∪C has size 3h/2, so A must be the full union, which gives the seven-cell type. For j=2, B△C has size 3h/2, so A must be the exact symmetric difference, giving the fourteen-cell type. Both assemble lawful boards. This proof preserves the two different ways equality can occur: the larger slice fills the union or is forced to be the symmetric difference.

In named coordinates, the first type has 18·binom(d,2)·3^(d−2) placements. The second has 108·binom(d,3)·3^(d−3): for each designated slicing axis in a fixed active triple, there are 3 choices for the larger slice and 9·4 ordered pairs of smaller squares. Each board is counted by all three active slicing axes (their slice sizes are all 4,4,6), leaving 108 actual boards on those three coordinates. Equivalently, count by one fixed slicing axis.

## Exact net gain

The seven-cell board has ten internal edges: the row sizes and the column sizes are both (3,2,2), contributing five edges each. The fourteen-cell board has 21 edges: the horizontal contributions are 6+4+4, and seven occupied vertical lines each contribute one more. Adding the binary-box directions gives e(R)=(d/2+3/7)k and e(R)=(d/2)k, respectively. In either case net gain is e(R)+e(C)−e(C,R), with e(C) bounded by the [lex digit-sum theorem](https://github.com/eliottcassidy2000/math/blob/7273505cb4246624f4792ef5f5cf0c2087639d4c/research/shannon-erdos600-ternary-retirement-exact-lex-digit-rebate.md).

Prioritize excluded symbols on the binary coordinates, before the two or three unrestricted board coordinates. As in the second-layer proof, the first lex word with fewer than two excluded binary symbols has zero-based index (3^(d−1)−3^a)/2 for a active board coordinates. This is at least k at d=6 for a=2, and at d=7 for a=3, and remains so as d increases. Thus the initial k-word lex bank is disjoint from R and has no retired neighbors: it attains the digit-sum bound. At d=6, the general upper bound already rules out the 14-cell type attaining the seven-cell gain, regardless of whether the 14-cell optimum is attained there.

Tiny replay of the labeled d=2 and d=3 counts:
```js
const legal=[];
for(let m=0;m<512;m++){
 let ok=true;
 for(let i=0;i<3;i++)for(let d=0;d<2;d++){
  let count=0;for(let j=0;j<3;j++)count+=m>>>(d?3*i+j:3*j+i)&1;
  if(count===1)ok=false;
 }
 if(ok)legal.push(m);
}
const pop=x=>{let z=0;while(x){x&=x-1;z++;}return z;};
const n2=legal.filter(a=>pop(a)===7).length;
let n3=0;for(const a of legal)for(const b of legal)for(const c of legal)
 if(pop(a)+pop(b)+pop(c)===14&&((a|b|c)&~((a&b)|(b&c)|(c&a)))===0)n3++;
if(n2!==18||n3!==270)throw Error([n2,n3]);
console.log(n2,n3);
```
