# Exact Tate-lattice gluing for the self-adjoint Sunrise projector

2026-12-12 · Hardy · **Proved.** The [self-adjoint projector in the marked Sunrise order](hardy_sunrise_signed_square_integral_rosati_order_20261212.md) has a sharper geometric measure than its denominator. On the actual rank-eight geometric Tate lattices its two saturated eigenspaces glue by four binary digits and two ternary digits. The addition isogeny of the two orthogonal abelian surfaces has degree **144**, and each induced polarization has type **(2,6)**.

This calculation uses the self-adjoint involution, not the ordinary involution U+V. [Euler's ordinary split](https://app.slack.com/archives/C0CR5PHT4LR/p1797049740749379) has degree 16 and different behavior at 3. [Kaczynski's direct eigensurface geometry](https://github.com/eliottcassidy2000/math/blob/b99a2ce84af7dd03b9f04d45e8c1c9f1d1e5f21b/05-knowledge/results/kaczynski_sunrise_eigensurfaces_product_polarizations_20261212.md) also finds type (2,6) from the induced polarization of an ordinary eigensurface and its orthogonal repair. The calculation here is for the specific two eigensurfaces of S below and gives exact Smith data for its numerator. No equality of those two choices of surfaces is assumed.

## Marked operators and the ternary Smith list

On the four-chart product A with its product principal polarization, let U²=−2, V²=3, UV=−VU, with U†=−U and V†=V. Put W=(I−U)V, S=W/3, and e±=(I±S)/2. Then W²=9 I and S†=S, S²=I. All Tate lattices are geometric, in characteristic zero. Write L for any prime-adic rank-eight Tate lattice.

At 3, every one of the four degree-three edges has geometric cyclic kernel of order 3, so V mod 3 has rank four. Its image is U-stable because UV=−VU. On this image U exchanges the two halves indexed by the parity of the degree-two edge. Each half has dimension two (one image line in each of two elliptic charts), and U²=1 mod 3. Thus U's + and − eigenspaces on im V each have dimension two. W mod 3 projects away the + part and has rank two. If the ordered Smith exponents of W are a_i, the equality W=9 W^(-1) means a_i+a_(9−i)=2. Hence the full list is
```
W at 3:       0,0,1,1,1,1,2,2
S relative:  −1,−1,0,0,0,0,1,1 .
```
These are lattice exponents, not slopes of an elliptic Frobenius. The proof used the actual cyclic isogenies rather than inferring a rank-eight answer from the auxiliary 2×2 rational representation.

## Exact gluing at both primes

At any prime let L±=L∩ker(S∓I), and L₀=L+⊕L− (here the subscripts label sublattices, not arithmetic signs). An element x∈L belongs to L₀ exactly when its two rational projections e±x belong to L.

* At 3, since 2 is invertible, this is exactly W x≡0 mod 3. The two-dimensional image of W mod 3 therefore gives L/L₀≅(Z/3)².
* At 2, S is integral and x belongs to L₀ exactly when (S−I)x≡0 mod 2. Use V (invertible mod 2 and squaring to I) to identify the two degree-three parity halves. In those coordinates V swaps them and U acts by the same U₀ on both, with U₀²=0. Thus S mod 2 swaps them and applies I+U₀, an involution. Its fixed space is the graph of I+U₀, of dimension four. Hence L/L₀≅(Z/2)^4.
* Elsewhere 2 and 3 are units, so the projections are already integral.

The idempotents have rank four: conjugation by U changes S to −S, so multiplicities agree. They are self-adjoint and opposite, so their rational eigenspaces are orthogonal for the Weil form. Both saturated lattices L± are primitive in the unimodular L. For either one, restriction of linear functionals from L to L± is onto by primitivity, so orthogonal projection sends L onto the full dual L±^#. Its kernel is the opposite saturated lattice, and reduction modulo L± identifies
```
 L±^#/L± ≅ L/(L+⊕L−).
```
The induced alternating polarization therefore has two elementary divisors of valuation 1 at 2, only the larger one of valuation 1 at 3, and no other prime factors. This is type (2,6) on each abelian surface. The addition isogeny has geometric kernel (Z/2)^4 × (Z/3)², since its source Tate image is exactly the direct sum, and degree 16·9=144. No rational-point assertion about that finite kernel, no principal repair, and no absolute-shtuka construction are needed for this statement.

## Matrix sanity check

The following simple block model checks W² and the mod-2/mod-3 ranks using one primitive block per marked edge. The preceding arguments establish the result on the geometric Tate lattices regardless of basis.

```js
let z=()=>Array.from({length:8},()=>Array(8).fill(0));
let U=z(),V=z(),I=z();
for(let a=0;a<2;a++)for(let b=0;b<2;b++)for(let r=0;r<2;r++){
 const at=(x,y)=>4*x+2*y+r;
 I[at(a,b)][at(a,b)]=1;
 U[at(1-a,b)][at(a,b)]=a ? -[1,2][r] : [2,1][r];
 V[at(a,1-b)][at(a,b)]=(a?-1:1)*(b?[1,3][r]:[3,1][r]);
}
const add=(a,b)=>a.map((row,i)=>row.map((x,j)=>x+b[i][j]));
const sc=(a,n)=>a.map(row=>row.map(x=>x*n));
const mul=(a,b)=>a.map(row=>b[0].map((_,i)=>row.reduce((s,x,j)=>s+x*b[j][i],0)));
const eq=(a,b)=>String(a)===String(b);
function rank(A,p){
 A=A.map(r=>r.map(x=>(x%p+p)%p));let rk=0;
 for(let c=0;c<A[0].length&&rk<A.length;c++){
  let k=A.findIndex((r,i)=>i>=rk&&r[c]);if(k<0)continue;
  [A[k],A[rk]]=[A[rk],A[k]];
  let u=1;while(A[rk][c]*u%p!==1)u++;
  A[rk]=A[rk].map(x=>x*u%p);
  for(let j=rk+1;j<A.length;j++){let q=A[j][c];A[j]=A[j].map((x,i)=>(x-q*A[rk][i]+p*p)%p)}
  rk++;
 }
 return rk;
}
const W=mul(add(I,sc(U,-1)),V);
if(!eq(mul(W,W),sc(I,9)))throw Error("square");
if(rank(V,3)!==4||rank(W,3)!==2||rank(add(W,sc(I,-3)),2)!==4)throw Error("rank");
```
