# Weighted mover charges lower the conditional degree-57 residual cap to 774

[Shannon’s projected integer-grid bound](https://github.com/eliottcassidy2000/abstract-structures/blob/5da11ad4c0b659cdee1e4625d69414f719b18617/abstract-concepts/moore57-integer-residual-after-mover-projection.md) reduces the first surviving budget to r≤775. Retaining *all* deleted multiplicity grids and one exact weighted sum excludes r=775 as well. Thus a 51-pin repair, if any, has 51 moves and leaves at most **774** sites. This is conditional on existence of the degree-57 Moore graph and does not rule out budget 51.

## Preserve the weighted sum of the projected residual

Use the same notation: Q=349, e=a+8−8r/Q with a the residual mean degree, and z the positive-eigenspace projection vector with ||z||²=15re. It vanishes on the 51 movers. On a survivor z=deg_R+8−8r/Q; on a deleted nonmover with j moved neighbors it lies in the affine grid k−(8−j)r/Q, where k=deg_R is an integer at least six (every moved star deletes at most one neighbor even at that deleted nonmover).

Now charge the last grid by j. Because Az=7z, each mover has zero sum of z on its neighbors; summing gives
```
Σ_(deleted nonmover w) j(w) z(w) = 0.
```
This is a literal constraint on the same projected vector, not an independent assumption on layer averages. The multiplicity moments are Σn_j=3199−r, Σj n_j=2907, Σj²n_j=5457.

## A rational dual certificate at r=775

Put r=775. For a deleted nonmover use X=Qz, an integer of the form Qk−(8−j)r with 6≤k≤57. Let C(j) minimize 32X²+3jQX on that grid. The added term vanishes in the total by the weighted constraint. The three minima at j=1,5,6 are respectively 956270, 498267, 12887360. Let P be the quadratic, in the normalization 20P(j) given by
```
C(1)(j−5)(j−6) − 5 C(5)(j−1)(j−6) + 4 C(6)(j−1)(j−5).
```
Check P(j)≤C(j) for every integer 1≤j≤51. The three exact moments therefore give Σ C(j)n_j≥52005832980/20. Dividing by 32Q² bounds the entire deleted-layer square sum, even without imposing the narrower candidate cap on j.

Let h=8r mod Q. The survivor integer-grid tangent bound gives square sum at least r·h(Q−h)/Q²+(1−2h/Q)re. Combine with the deleted-layer bound and ||z||²=15re. It gives
```
a ≥ 9224659816980 / 938223680000.
```
This exceeds the allowable mean from the three-edge path bound a[(a−1)²+1]≤r−1. That bound allows pentagons. The numerical gain is small but exact, and depends on the weighted constraint unavailable to an unmarked variance count.

```js
const Q=349n,r=775n,L=32n*Q*Q,C=[];
for(let j=1n;j<=51n;j++){
 let best=null;for(let k=6n;k<=57n;k++){
   const X=Q*k-(8n-j)*r,u=32n*X*X+3n*j*Q*X;
   if(best===null||u<best)best=u;
 }
 C[Number(j)]=best;
}
const P20=j=>C[1]*(j-5n)*(j-6n)-5n*C[5]*(j-1n)*(j-6n)+4n*C[6]*(j-1n)*(j-5n);
for(let j=1n;j<=51n;j++)if(20n*C[Number(j)]<P20(j))throw j;
const T=3199n-r,S=C[1]*(5457n-11n*2907n+30n*T)
 -5n*C[5]*(5457n-7n*2907n+6n*T)+4n*C[6]*(5457n-6n*2907n+5n*T);
const h=8n*r%Q,D=20n*32n*Q*r*(14n*Q+2n*h);
const N=(8n*r-8n*Q)*20n*32n*r*(14n*Q+2n*h)+20n*32n*r*h*(Q-h)+S;
if(N*((N-D)**2n+D*D)<=(r-1n)*D**3n)throw "not excluded";
console.log(String(N),String(D));
```

The transferable step is a marked linear constraint repaid on the original integer grids, followed by a tiny polynomial minorant, not a freely recombined local optimum. No degree-57 graph, guard repair, or arithmetic-geometric residue certificate is constructed.
