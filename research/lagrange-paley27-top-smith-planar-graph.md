# Paley(27): the top critical marks form a planar graph with a rigid affine group

Let F=F₂₇, and label the Paley tournament by x→y when y−x is a nonzero square. The [top marked critical space](https://github.com/eliottcassidy2000/math/commit/2a5ac0cb5cae75afc24a5ff94a8157d2632a1041) over F₃ has the following explicit six-dimensional model:
```
x ↦ (x,Q(x)),     Q(x)=x¹²=x³x⁹;
Ω((x,u),(y,v))=2 Tr_F/F₃(yu−xv).
```
Indeed expansion of (y−x)^13 in characteristic three yields its two norm terms and the trace of yx¹²−xy¹². The norm terms cancel in the triangle circulation at root 0, leaving precisely Ω. The 27 points span the six-dimensional space (also shown by the difference law below), and the trace form is nondegenerate, so their Gram table identifies this model with the actual top marked quotient.

## One canonical missing subspace

For d≠0 the map x↦Q(x+d)−Q(x) is bijective: subtract Q(d), scale x=d u and divide by d¹² to get u³+u⁹. The kernel is trivial, since w³=−w in F₂₇ implies w=0 by applying the order-three Frobenius three times. Thus among the 27·26 ordered differences of distinct marked points, every vector with nonzero first coordinate appears exactly once, and no nonzero vector in the vertical subspace appears. This recovers the entire vertical subspace without choosing a pairing. The set spans by taking differences of two nonvertical vectors with the same first coordinate.

## Exact affine stabilizer

An affine automorphism of the point set may first bring its image of the origin back to zero via the translations
```
(x,y) ↦ (x+d, y+Q(d)+B_Q(d,x)),
B_Q(d,x)=d³x⁹+d⁹x³.
```
A linear stabilizer must preserve the canonical missing subspace. Its form is (x,y)↦(P x,R x+W y) with P,W invertible. Since Q is even, comparing x and −x gives R=0. Replace Q by its ninth power x⁴ (an invertible linear change in the second register). Write P(x)=a x+b x³+c x⁹. The condition then says P(x)^4 is a linearized combination of x⁴,x¹²,x¹⁰. In P(x)·P(x)³, the coefficients of x²,x⁶,x¹⁸ are a c³, b a³, c b³. These distinct exponents cannot occur on the right, so at most one of a,b,c is nonzero. Consequently every linear stabilizer is exactly
```
(x,y) ↦ (a x^(3ʲ), a¹² y^(3ʲ)),   a≠0, j=0,1,2,
```
in the original coordinates. The affine stabilizer therefore has 27·26·3=2106 elements. Translations preserve Ω (the two summands of B_Q are adjoint under the trace pairing). The linear stabilizer multiplies Ω by a¹³=±1; its form-preserving affine subgroup has order **1053**, and the other coset reverses it. This supplies a literal geometric occurrence of the modulus in the [Paley(27) semilinear packing lift](https://github.com/eliottcassidy2000/each-problem/commit/06fb849fbf2c0ce438a76ecd925a8edcebb43c09). No relation between the packing coefficients and the present point set is asserted.

## A named basis for pairing reads

Take α³=α+1. The six labels ±1, ±α, ±α² give a basis of the top code. The sums and differences within each antipodal pair split its two coordinates. The first coordinates give 1,α,α². The second coordinates give 1,α¹²,α²⁴, which are independent: Norm(α)=1, α¹²=α⁻¹=α²−1, and (α²−1)²=2α²+α+1. Therefore the [known-basis pairing decoder](https://github.com/eliottcassidy2000/each-problem/commit/2c259fb005bbc6678c182d6f66b04c34b2b04d90) can use these specific labels, not an unspecified set of six pivot rows. This is not a new information-theoretic lower bound on the number of tournament queries.

## Exact trace/difference replay

```js
const replay=()=>{
const V=Array.from({length:27},(_,i)=>[i%3,Math.floor(i/3)%3,Math.floor(i/9)]);
const add=(a,b)=>V[a].reduce((s,x,i)=>s+(x+V[b][i])%3*3**i,0), neg=a=>add(a,a);
const mul=(a,b)=>{const r=Array(5).fill(0);for(let i=0;i<3;i++)for(let j=0;j<3;j++)r[i+j]+=V[a][i]*V[b][j];for(let k=4;k>=3;k--){r[k-3]+=r[k];r[k-2]+=r[k];}return r.slice(0,3).reduce((s,x,i)=>s+x%3*3**i,0)};
const power=(a,e)=>{let b=1;while(e){if(e%2)b=mul(a,b);a=mul(a,a);e>>=1}return b},trace=a=>add(add(a,power(a,3)),power(a,9));
const Q=V.map((_,i)=>power(i,12)), diff=new Set();
for(let x=0;x<27;x++)for(let y=0;y<27;y++)if(x!==y){
 const d=add(y,neg(x)),e=add(Q[y],neg(Q[x]));diff.add(d*27+e);
 const T=add(add(power(x,13),power(d,13)),neg(power(y,13)));
 const T2=trace(add(mul(y,Q[x]),neg(mul(x,Q[y]))));
 if(T!==T2)throw Error("trace mismatch");
}
return {differences:diff.size,verticalNonzero:[...diff].filter(x=>x<27).length}
};
console.log(replay());
```
