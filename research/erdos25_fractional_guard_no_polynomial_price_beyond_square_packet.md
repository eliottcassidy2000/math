# Beyond the square omission packet, no single polynomial can price the guards

[Hardy's square inverse](https://github.com/eliottcassidy2000/math/commit/08b9ac6d2456dddb2d0c700984fd971f1107e4bb) supplies nonnegative dual prices at the candidate cap 1/(k+r−1) on k+r slots. Could one extend it to larger packets by a formula of higher polynomial degree, choosing prices for every row simultaneously? There is a general obstruction. It applies even if the numerical cap itself eventually proves sufficient.

Let 1≤r<k≤n. Normalize weights x to sum 1 and cap max_i x_i at c. A price selection assigns y_T(x)≥0 to each k-set T and satisfies Σ_(T⊇A) y_T(x)=∏_(i∈A)x_i for every r-set A. Assume n≥k+r+1 and c>1/(n−1), in particular at the proposed cap on all sizes beyond square. Then:

1. There is **no single polynomial price selection**, of any degree, even if it is only required on strictly positive allowed profiles.
2. If prices admit one rational selection with polynomial numerators and a common polynomial denominator Q on the normalized simplex, then deg Q≥k+r using intrinsic affine coordinates (assuming a nonzero denominator). After homogenizing to its degree, every denominator monomial uses at least k+r distinct variables. At minimal degree it must be a linear combination of the squarefree k+r-fold products.

## A vanishing argument, not a counterexample to saturation

For each coordinate i there is a relatively open patch of the face x_i=0 on which every other weight is strictly within the cap: take the uniform profile on its n−1 other coordinates. For each row T containing i, choose a guard A⊆T containing i. Positivity bounds 0≤y_T≤∏_(j∈A)x_j at every strictly positive allowed profile. Approaching that patch from the interior forces y_T to zero. Hence its numerator P_T also vanishes on the whole coordinate face as a polynomial identity, even if Q vanishes there. On the affine simplex, each coordinate linear function x_i is an irreducible factor and these factors are pairwise nonassociate. Therefore P_T is divisible by ∏_(i∈T)x_i. Multiplying the guard equations by Q gives polynomial identities on the whole affine simplex because they hold on an interior open set.

Now restrict to the face on a set S of m slots, r≤m<k+r. Prices for rows not contained in S have zero numerator by the established divisibility. If Q were not identically zero on this face, the product marginals would lie in the column space of the ordinary r-by-k incidence on an open subset there. But on that open set the product monomials span every marginal coordinate: a linear relation, homogeneous of degree r, vanishing on an open normalized patch vanishes on an open cone and is identically zero. The incidence has fewer columns than rows. For m<k there are no columns; for k≤m<k+r one has m−k<min(r,m−r), hence binom(m,k)<binom(m,r). This contradiction forces Q to vanish on every such face.

Homogenize Q with the linear form Σx_i. It vanishes on every coordinate subspace with support size k+r−1, so no monomial supported on fewer than k+r coordinates can remain. If Q=1 the conclusion is already impossible, proving the polynomial assertion. This does not prohibit a piecewise price rule, a rational rule of sufficient degree, or individual feasible prices. It does not decide whether the sharp candidate cap holds beyond the square packet.

## The simplest square-average continuation is genuinely signed

For k=4,r=3,n=8, average the square inverses over all one-slot deletions and divide by five (each triple marginal survives exactly five deletions). This is an equivariant linear exact right inverse. For a proposed row T, let A_i=e_i(x_T), B_i=e_i(x_{outside T}); work here with total 6 and cap 1, scaling back afterwards. The resulting price is
```
(12 A_3 − 3 A_2 B_1 + 2 A_1 B_2 − 3 B_3)/60.
```
Indeed the square coefficient for a guard meeting the omitted triple j times is (1/4,−1/12,1/12,−1/4)_j. For an outside intersection of size j the row appears in binom(4−j,3−j) relevant deleted packets. This gives the formula. For T weights (1,63,128,128)/128 and outside weights (96,96,128,128)/128, the price is exactly −347/1966080. All weights are positive and at the candidate cap or below; perturbation toward uniformity keeps the negative sign even with strict cap. This negative value is a failure of this price formula, not evidence that no other prices exist.

```js
const N=8,k=4,r=3,x=[1n,63n,128n,128n,96n,96n,128n,128n],den=128n;
const pc=n=>{let c=0;for(;n;n&=n-1)c++;return c;};
const choose=(n,t)=>{if(t<0||t>n)return 0;let b=1;for(let j=1;j<=t;j++)b=b*(n-j+1)/j;return b;};
const U=Array.from({length:1<<N},(_,i)=>i);
const guards=U.filter(z=>pc(z)===r),rows=U.filter(z=>pc(z)===k);
const prod=a=>x.reduce((b,w,i)=>(a>>i&1)?b*w:b,1n);
const c=[3n,-1n,1n,-3n];
const Y=rows.map(T=>guards.reduce((v,A)=>{
 const j=pc(A&~T);return v+c[j]*BigInt(choose(N-k-j,r-j))*prod(A);
},0n));
for(const A of guards){
 const total=rows.reduce((z,T,i)=>(A&T)===A?z+Y[i]:z,0n);
 if(total!==60n*prod(A))throw Error('margin');
}
const p=Y[rows.indexOf(15)];
if(p!==-22208n||p*1966080n!==-347n*60n*den**3n)throw Error('signed price');
console.log({marginals:guards.length,negative:String(p),scale:String(60n*den**3n)});
```
