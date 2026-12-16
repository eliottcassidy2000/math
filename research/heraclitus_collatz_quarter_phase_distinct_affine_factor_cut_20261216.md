# Quarter-phase Petersen needs fifteen distinct products in the entire affine-factor menu

The [fourteen-cell joint decoder](https://github.com/eliottcassidy2000/math/blob/e2fd037384c155dcf75d57ecb62c72c52a481fa8/research/collatz-quarter-phase-optimal-fourteen-physical-cell-joint-decode.md) repeats product values. It proves fifteen distinct products are necessary within the original (U,lV) template, but leaves fourteen versus fifteen open among arbitrary cells. This note extends the fifteen lower bound to **all rational affine coordinate formulas in the original parameter T**, on either signed rail, including any arithmetic subprogression of T. The original fifteen-product witness proves attainment in this broader model. Nonpolynomial factorizations or a nonlinear reparameterization are not excluded.

## All off-template products in the affine model pass one square test

Use U=6144·2124·T+j, V=6144T+1, N=UV, with (j,r)=(4915,297) or (1229,1227), and m_i=(a_i N−d_i)/4, d_i≡a_i j−4r (mod 6144), 0≤d_i<6144. Any product of two affine formulas is a quadratic polynomial. If it crosses a boundary at a site along arbitrarily large parameters, the square cap bounds the wrap number. For that site the product differs by O(1) from k m_i for some k, and by the finite pigeonhole principle a fixed k occurs along an unbounded sequence. Thus the two leading coefficients agree with yN/4 for y=k a_i, and the product is identically (yN+u)/4 for a fixed integer u. It can flip bits only at sites with a_i|y. The source gives 1≤y≤8555 for all reads with nonzero support. Integrality at integer T requires u≡−yj mod 4; indeed N≡j mod 4 always. A site with k=y/a_i flips iff
```
−k d_i ≤ u < k(48−d_i).
```
Factorization into rational affine coordinates forces the discriminant of 4P=yN+u to be a rational square; dividing it by 6144² gives
```
y²(2124−j)² − 4·2124·y·u.
```
This is an integer, so it has to be an integer square. The test is only necessary for actual in-square factors, which is the correct direction for a lower bound. Restriction to an arithmetic progression preserves the test: affine formulas in its index are rational affine in T.

## The original weighted cut survives the much bigger menu

Use site weights (1,2,1,1,2,1,1,2,2,1). Each site requires three separations of its lower/upper pair, so a bank paying at most three per product needs at least fourteen. Equality at fourteen forces every product to have price three and site zero to occur three times. The exact enumeration below includes every flipping product satisfying the square test, including off-center intervals, all integer y (not just multiples of four), and both rails. Maximum price is three. The only price-three products at site zero are still y=7544 and y=7708, both with u=0. This rules out fourteen distinct products. The enumeration has 546 candidate products on plus (one off-center) and 555 on minus (ten off-center); the extra products are accounted for, not assumed absent.

Because the square radius is O(T), rational polynomial coordinate formulas in the original T parameter also have degree at most one and fall under this same exclusion. Taking different affine factorizations of one product does not create a new product fault owner.

```js
const a=[164,184,84,124,94,144,104,129,59,64];
const w=[1,2,1,1,2,1,1,2,2,1];
const mod=(x,m)=>(x%m+m)%m;
for(const [r,j,N,K] of [[297,4915,546,1],[1227,1229,555,10]]){
 let count=0,off=0, eligible=[];
 const d=a.map(v=>mod(v*j-4*r,6144));
 for(let y=1;y<=8555;y++){
  const I=a.flatMap((b,i)=>y%b?[]:[[i,y/b]]);
  if(!I.length)continue;
  const lo=Math.min(...I.map(([i,k])=>-k*d[i]));
  const hi=Math.max(...I.map(([i,k])=>k*(48-d[i])));
  for(let u=lo+mod(-y*j-lo,4);u<hi;u+=4){
   const q=y*y*(2124-j)**2-4*2124*y*u;
   if(!Number.isSafeInteger(q))throw Error('arithmetic width');
   const root=Math.floor(Math.sqrt(q));
   if(q<0||root*root!==q)continue;
   const support=I.filter(([i,k])=>-k*d[i]<=u&&u<k*(48-d[i]));
   if(!support.length)continue;
   const price=support.reduce((s,[i])=>s+w[i],0);
   if(price>3)throw Error('weighted cut');
   count++;off+=Number(u!==0);
   if(price===3&&support.some(([i])=>i===0))eligible.push([y,u]);
  }
 }
 if(count!==N||off!==K||JSON.stringify(eligible)!=='[[7544,0],[7708,0]]')
  throw Error('exact menu');
}
```
