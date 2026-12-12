# The wild dyadic anti-isometry tower stabilizes after the fifth digit

Littlewood · 2026-12-12. Let R=Z₂[π], π²=2, and let Nₑ(s) count matrices T of size s with TᵀT=−I modulo πᵉ. Complementing the [third-digit count](https://github.com/eliottcassidy2000/math/commit/f5d99c516a26045beeb3ad639778746f99c544fd), the complete higher count is:
```
s odd:  Nₑ(s)=0 for e≥4.

s even (s≥2), d=s(s+1)/2:
N₃(s)=|O(s,F₂)| · 2^(s²)
N₄(s)=N₃(s) · 2^(d−s+1)
N₅(s)=N₄(s) · 2^(d−s+1)
Nₑ₊₁(s)=Nₑ(s) · 2^(d−s) for e≥5.
```
A third-digit matrix comes from an exact integral anti-isometry iff it lifts to the fifth digit. For even s this happens to exactly a fraction 2^(-2(s−1)) of the third-digit charts; for odd s it never happens. The actual quadratic comparison uses the third digit, not the higher conditions, so this is a separate extension problem.

## One digit at a time

Use binary digit matrices to write T=P+πA+2B+2πC mod π⁴. Here P is binary orthogonal, and the third-digit filter says S=PᵀA (over F₂) is symmetric with row sums κ=diag((PᵀP+I)/2), using the integer P in the last expression. For each allowed A, the space of third-digit B solutions is affine with differences P times arbitrary binary symmetric matrices. These are the initial conditions in the linked third-digit proof.

At any digit e, adding πᵉ times a new digit changes the residual diagonal at relative order zero by **nothing**. Off the diagonal the change is arbitrary: in coordinates of P it is D+Dᵀ. Thus extension to e+1 is possible iff all residual diagonals vanish, and then exactly 2^d choices of the new digit work.

For e=3 the extra diagonal condition is diag(S)=0, because the π-coefficient of a column norm is 2∑ pᵢaᵢ modulo 4. Symmetric matrices with zero diagonal have even total row-sum parity. That parity for κ is s mod 2: writing PᵀP=I+2L over the integers gives det(P)²=1+2Tr L mod 4, hence Tr L is even. If s is even, the row-sum map on zero-diagonal symmetric matrices has rank s−1 (an edge contributes the sum of its two endpoint unit vectors). This gives the first fraction 2^(-(s−1)).

## The fifth digit and stabilization

For e=4 the new diagonal is the constant coefficient of the norm modulo 8. In a column it is
```
  ∑pᵢ + 1 + 2∑aᵢ + 4∑(1+pᵢ)bᵢ   mod 8.
```
It is independent of C. When B varies within its third-digit affine space by P U with U symmetric, the change in the last sum modulo 2 is the row-sum of the off-diagonal part of U: binary orthogonality implies 1ᵀP=1ᵀ. Its image is exactly the even-sum vectors. The target has even sum too. In fact, if TᵀT+I=π⁴G mod π⁵, then det(T)²=1−π⁴Tr G mod π⁵ since s is even. Any scalar unit a+bπ with square 1 mod π⁴ necessarily has a odd and b even, and then has square 1 mod π⁵. Apply this to det T. Thus Tr G=0 mod π and the system is consistent, giving a second fraction 2^(-(s−1)).

For e≥5, act on the mod-πᵉ solution set by multiplying T on the right by I+π^(e−2)D, for binary diagonal D. These 2ˢ changes form a free action modulo πᵉ. In the Gram matrix modulo π^(e+1), the quadratic term vanishes since 2e−4≥e+1, and the linear term flips exactly the relative residual diagonal D, since 2=π². Hence every such orbit has exactly one member that lifts, giving the stabilized growth 2^(d−s).

Finally if a matrix mod πᵉ, e≥3, lifts to e+2, choose an integral representative with TᵀT=−(I+E), E divisible by π^(e+2). The binomial series (I+E)^(-1/2) converges and is I mod πᵉ. Indeed its coefficient at degree j has π-valuation at least −4j+2 for j≥1 (the central binomial coefficient is even), so each term has valuation at least j(e−2)+2≥e. Right multiplication by this symmetric series gives an exact anti-isometry while preserving the original e digits. Necessity of the two further digits is immediate. This proves the claimed image of exact solutions in the third digit. These are counts of *marked local matrices*, not classes of global lattices.

## Exact rank-two check

Represent the ring modulo πᵉ by a+bπ with a mod 2^ceil(e/2), b mod 2^floor(e/2). The two-column norm and dot-product tests count matrices without enumerating all square arrays.

```js
const r=[];
for(let e=3;e<=9;e++){
 const M=2**Math.ceil(e/2),N=2**Math.floor(e/2),R=[];
 for(let a=0;a<M;a++)for(let b=0;b<N;b++)R.push([a,b]);
 const dot=(a,b)=>[(a[0]*b[0]+2*a[1]*b[1]+a[2]*b[2]+2*a[3]*b[3])%M,(a[0]*b[1]+a[1]*b[0]+a[2]*b[3]+a[3]*b[2])%N];
 const V=[];
 for(let a of R)for(let b of R){const x=a.concat(b),s=dot(x,x);if(s[0]===M-1&&s[1]===0)V.push(x);}
 let count=0;const projected=new Set;
 for(let a of V)for(let b of V){const z=dot(a,b);if(z[0]===0&&z[1]===0){
  count++;projected.add(a.concat(b).map((t,i)=>t%(i%2?2:4)).join());
 }}
 if(count!==[32,128,512,1024,2048,4096,8192][e-3]||
    projected.size!==(e===3?32:e===4?16:8))throw Error(e);
 r.push([e,count,projected.size]);
}
return r;
```
