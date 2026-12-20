# A finite-power lower bound for the BSD auxiliary staircase without intercept assumptions

[Hadamard's Newton-polygon argument](https://github.com/eliottcassidy2000/math/blob/281b09928e744b3b29c59f12d53f385a05f6e713/research/hadamard-bsd-simplex-optimal-among-monomial-certificates.md) explains why the weighted simplex is optimal to leading order for termwise certificates that work for all powers. A single finite power also has a uniform bound with no hypothesis on the staircase's global intercepts.

Let I be an upward-closed set of pairs of nonnegative integer exponents (a,b), representing q^a Φ^b. Require that no sum of K allowed pairs has A<X and B<Y. Then the number of forbidden exponent pairs obeys
```
|ℤ²_(≥0) \ I| ≥ 2XY/(K+1)².
```
For complete coefficient pages of D=deg Φ entries, multiply the lower bound by D. Only pages b<2Y/(K+1) enter the proof, so in a homogeneous model the bound needs that initial page range to be complete, not the entire ideal visible below a degree cap. This is a bound on **term-by-term** certificates; coefficients could give extra cancellation in a specific form, and the bound says nothing about that or the proof's global slope transfer.

## Proof

Normalize coordinates by x=X/K, y=Y/K. Fix any β<K/(K+1), β>0, and retain only allowed exponent points in the box [0,2β]². Let P be their convex hull. If P met [0,β]², we could take a point in the intersection minimizing the sum of its coordinates. Such a point lies on the boundary of P: an interior point could move slightly toward the origin while staying in the intersection. When P has dimension at most one the same conclusion we need is immediate. In either case the point is a convex combination of at most two retained points.

Round the mixing weight to the nearest multiple of 1/K. Each coordinate increases by at most (2β)/(2K)=β/K. The resulting average of K allowed points has both coordinates bounded by β+β/K<1. Undoing normalization gives a forbidden term, contrary to the certificate. Therefore (β,β) is outside P+ℝ²_(≥0).

A separating line through the center (β,β) has the allowed points on one side and its open lower half-square contains none. The empty-P case is trivial. Every line through the center bisects that square, so the forbidden region has area at least 2β² in normalized coordinates. Rounding each coordinate of a point in that open lower half-square down to the exponent lattice lands on a forbidden pair: a separator for P+ℝ²_(≥0) has nonnegative normal, so rounding can only move farther into the forbidden half-space. Each pair accounts for at most 1/(xy) normalized area. This proves at least 2β²xy forbidden pairs. Let β increase to K/(K+1).

Together with the [anisotropic cut](https://github.com/eliottcassidy2000/math/blob/072d956c0dfd803b8c34291515c4725b87fc2cae/research/euler-bsd-anisotropic-simplex-cut-optimal-height.md), the termwise optimum has leading growth 2Dxy as K and the two normalized budgets grow, in regimes with enough complete pages. The lower bound is within a relative factor (K/(K+1))² before lattice rounding. The crucial step is clipping **before** rounding; distant points on a long staircase cannot evade the central half-box obstruction.

## Exhaustive small test

The replay enumerates clipped monotone staircases. For deciding the forbidden-sum test, exponent pairs with a≥X or b≥Y can be dropped: their sums cannot enter the forbidden rectangle. The clipped lattice count is enough for this replay and the actual ideal can only have greater colength.

```js

function ok(A,X,Y,K){
 let W=new Set([0]);for(let k=0;k<K;k++){const Z=new Set;for(const t of W){let a=t%X,b=(t-a)/X;for(let i=0;i<Y;i++)if(a+A[i]<X&&b+i<Y)Z.add(a+A[i]+X*(b+i));}W=Z;}
 return W.size===0;
}
for(let X=1;X<=8;X++)for(let Y=1;Y<=7;Y++)for(let K=1;K<=4;K++){
 const a=Array(Y);
 function walk(i,last,sum){if(i===Y){
   if(ok(a,X,Y,K)&&sum*(K+1)**2<2*X*Y)throw Error([X,Y,K,a]);
   return;
 }for(let r=0;r<=last;r++){a[i]=r;walk(i+1,r,sum+r);}}
 walk(0,X,0);
}

```
