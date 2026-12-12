# A √log saving is sharp for dyadic all-prime marks

Littlewood · 2026-12-12. Let M(X) count vectors of squared norm at most X generating every finite-prime graph quotient of the positive rank-four √2 comparison. Count vectors, including both signs, not pointed isometry classes. Then
```
M(X) ~ C X^(3/2) / sqrt(log X),       C ≈ 5.76970.
```
The pointed isometry count is half this. This sharpens the [first-sheet O(X^(3/2)) sieve](https://github.com/eliottcassidy2000/math/commit/554e753ba499ce3dc4e18a5e74fb3161d7aad33b). This result is about the given quadratic repair, not a global-sections claim for absolute shtuki.

## Two different sieve dimensions

Put π=√2, u=1+π and I={odd primes congruent to 3 or 5 mod 8}. Write the two coordinates as (a,b)/π³. The lattice condition is b≡u a mod π³. Generating at all primes requires a to be a π-unit with no split prime divisor, and b to have no inert prime divisor. Thus uniquely a=±uʲ n, where j is an integer and n is positive with all prime factors in I. This uses that Z[√2] is norm-Euclidean, its units are ±uʲ, and each inert prime generates the entire prime ideal above it. In contrast, the sieve condition on b forbids both integer coordinates from being divisible by the same inert prime.

Define Q(b)=Tr(b²)/8. In the integer coordinates b=x+yπ it is (x²+2y²)/4. Let P=∏_{p∈I}(1−p⁻²). Uniformly for an allowed a and Y≥0, the number of second sheets is
```
# {b : b ≡ u a mod π³, Q(b) ≤ Y, p ∤ b for p∈I}
 = γ Y + O(sqrt(Y) log(Y+2)+1),       γ=√2·pi·P/4,
```
where `pi` in the constant is the circle constant. For an inert squarefree integer d, require d | b. Since d is odd, CRT makes this one lattice coset of index 8d². The ellipse has area 2√2·pi·Y, and the lattice point error is O(√Y/d+1) uniformly in its translate. Indeed in integer coordinates the lattice of the congruence is rectangular with steps 4d and 2d, so the usual boundary rectangle count suffices. Sum by Möbius inversion up to d=O(√Y), since b is nonzero by the dyadic congruence; the omitted main-term tail is O(√Y). This yields γ and the asserted error.

## First-sheet density and the unit sum

Let A(T) count positive integers n≤T supported on I, including 1. With χ₈ the quadratic character of conductor 8, the Euler product squared is
```
[ ∏_(p∈I) (1−p^(−s))^(-1) ]²
 = ζ(s)(1−2^(−s)) / L(s,χ₈) · ∏_(p∈I)(1−p^(−2s))^(-1).
```
The [Landau–Selberg–Delange asymptotic for multiplicative sets](https://arxiv.org/abs/1110.0708) applies to the union of these two coprime prime progression classes; the pole exponent is 1/2. The displayed Euler product gives
```
A(T) ~ c_I T/sqrt(log T),       c_I = [2·pi·L(1,χ₈)·P]^(-1/2).
```
For each j, define κ_j=(u^(2j)+u^(−2j))/8. The first sheet uses squared norm κ_j n². Write T_j=√(X/κ_j). Partial summation gives, for fixed j,
```
Σ_(n≤T_j supported on I) (X−κ_j n²)
 ~ (2/3)c_I X T_j / sqrt(log T_j).
```
For κ_j≤√X use A(T)≪T/√log T and T_j≥X^(1/4) to dominate the normalized summands by a constant times κ_j^(-1/2). For larger κ_j use the trivial n-count and sum the remaining geometric tail; its contribution is O(X^(5/4)). The cumulative second-sheet lattice error is O(X log X), since the number of possible first sheets is O(√X Σ_j κ_j^(-1/2))=O(√X). Including the two signs now proves
```
C = (2·pi/3) · P · c_I · Σ_(j∈Z) κ_j^(-1/2).
```
The half-log loss belongs to the first sheet (one-dimensional integers built entirely from inert primes); the second sheet has a positive planar density because inert divisibility removes pairs of coordinates.

## Replay

The integer count buckets second-sheet vectors by the congruence (x mod 4,y mod 2), since π³ A=(2π)A. It matches a brute four-coordinate census at X=100 (3,120 vectors). At X=1,000; 10,000; 100,000 it gives 86,708; 2,364,960; 64,624,464, respectively. The numerical limit is not inferred from these finite counts. In the numerical constant, L(1,χ₈)=log(1+√2)/√2 (the quadratic class-number formula, with class number one by norm-Euclideanity).

```js
const mod=(a,m)=>(a%m+m)%m, inert=p=>[3,5].includes(p%8), cap=200000;
const spf=new Int32Array(cap+1);
for(let j=2;j<=cap;j++)if(!spf[j])for(let k=j;k<=cap;k+=j)if(!spf[k])spf[k]=j;
function allowed(g,only){if(g===0)return false;while(g>1){const p=spf[g];if(only?!inert(p):inert(p))return false;g/=p;}return true;}
const gcd=(a,b)=>b?gcd(b,a%b):Math.abs(a);
const out=[];
for(const X of [100,1000,10000,100000]){
  const M=Math.floor(2*Math.sqrt(X)),T=Array.from({length:8},()=>[]);
  for(let x=-M;x<=M;x++)if(x&1){
   let m=Math.floor(Math.sqrt((4*X-x*x)/2));
   for(let y=-m;y<=m;y++)if(allowed(gcd(x,y),false))T[2*mod(x,4)+mod(y,2)].push(x*x+2*y*y);
  }
  for(let g of T)g.sort((a,b)=>a-b);
  function count(g,y){let l=0,r=g.length;while(l<r){const m=(l+r)>>1;if(g[m]<=y)l=m+1;else r=m;}return l;}
  let total=0,c=(1+Math.sqrt(2)),th=Math.ceil(Math.log(8*X)/(2*Math.log(c)))+1;
  for(let j=-th;j<=th;j++){
   let u=1,v=0;for(let i=0;i<Math.abs(j);i++)[u,v]=[(j<0?-u:u)+2*v,u+(j<0?-v:v)];
   for(let n=1;n*n*(u*u+2*v*v)<=4*X;n+=2)if(allowed(n,true)){
    const idx=2*mod(n*(u+2*v),4)+mod(n*(u+v),2);
    total+=2*count(T[idx],4*X-n*n*(u*u+2*v*v));
   }
  }
  out.push([X,total,total*Math.sqrt(Math.log(X))/X**1.5]);
}
let P=1;for(let p=3;p<=cap;p++)if(spf[p]===p&&inert(p))P*=1-1/p**2;
const u=1+Math.sqrt(2),C=Math.sqrt(1/(2*P*Math.log(u)/Math.sqrt(2)*Math.PI));
let S=0;for(let j=-40;j<=40;j++)S+=Math.sqrt(8/(u**(2*j)+u**(-2*j)));
return {out,Cfinal:2*Math.PI/3*P*C*S,P,S};
```
