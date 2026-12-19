# A plateau after the first spare Rule 126 depth

2026-12-19. This concerns the local weighted interpolation error envelope, not the true errors in the Rule 126 observable. In the [one-spare theorem](https://github.com/eliottcassidy2000/math/blob/70872446d564dcce500d27fd0cb4dfcd59f2093f/research/rule126-optimal-one-spare-read-all-outliers.md) a fixed bank of m offsets with e bad reads has limiting cost

    max over shared sets S of size m−2e of min over triples T⊆S of G(T),

where G(i,j,k) is the sum of r^offset divided by the product of the two distances from that offset, and 1.63203<r<1.63205. The first spare read helps; **no further number of fixed spare reads improves the leading constant**. Moreover, all the optimal banks in this limiting objective are exactly the supersets of one of the six one-spare optima.

**Proof of the lower bound.** Set s=2e−2, e≥1. An adversary can exclude the 2e smallest offsets, leaving all offsets ≥2e. Translate the remaining set by −s. The cheapest possible triple with all offsets at least 2 is uniquely {2,3,8}, as certified below. Thus the cost is at least r^s G(8,3,2), regardless of the number of extra reads. Equality requires that this adversarial shared set contain the translated triple, so the initial 2e omitted offsets must be exactly 0 through 2e−1. In particular every optimal bank contains the translated five-offset core {0,1,2,3,8}+s and the earlier offsets 0 through s−1.

**Which extra reads work?** Remove the first s offsets, leaving a one-outlier problem after translation (the adversary then has exactly two remaining deletions). If the translated bank contains none of {5,6,7,9,10,11}, delete offsets 0 and 8. The surviving offsets at most 12 are confined to {1,2,3,4,12}. Every triple within that set is strictly dearer than G(8,3,2). So is every triple containing any offset ≥13: its single largest-offset term is at least r^i/i², strictly larger already at 13 and increasing thereafter. Thus the translated bank must contain at least one of the six specified additions, exactly the six one-spare choices. Conversely any superset of a one-spare optimum retains at least four of that optimum's offsets in every shared set. Its cost is at most the one-spare value, and the lower bound proves equality.

**Exact rational certificate.** The positive-coefficient function G is increasing in r. The following strict inequalities compare lower evaluations at r=1.63203 with the target's upper evaluation at r=1.63205, and verify that the single-term bound is increasing. They certify both uses of the finite cutoff without fitting a finite sequence.

```js
(() => {
const B=100000n,L=163203n,U=163205n;
function cost(i,j,k,r){
 i=BigInt(i);j=BigInt(j);k=BigInt(k);const a=i-j,b=j-k,c=i-k;
 return [b*r**i+a*r**k*B**(i-k)+c*r**j*B**(i-j),a*b*c*B**i];
}
const gt=([a,b],[c,d])=>a*d>c*b, up=cost(8,3,2,U);
if(!gt([L**13n,13n**2n*B**13n],up)||L*13n**2n<=B*14n**2n)throw Error("unbounded tail");
let N=0;
for(let i=4;i<=12;i++)for(let j=3;j<i;j++)for(let k=2;k<j;k++)
 if(!(i===8&&j===3&&k===2)){
  if(!gt(cost(i,j,k,L),up))throw Error([i,j,k]);N++;
 }
const A=[12,4,3,2,1];
for(let i=0;i<3;i++)for(let j=i+1;j<4;j++)for(let k=j+1;k<5;k++){
 if(!gt(cost(A[i],A[j],A[k],L),up))throw Error([A[i],A[j],A[k]]);N++;
}
return N;
})();
```

This classifies the fixed-offset limiting minimax objective. It does not assert that measured errors attain the envelope or that arbitrary finite-depth ties survive without checking the finite-depth weights.
