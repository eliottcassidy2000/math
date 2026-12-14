# Reverse engineering an integral object from perfect local views

**Exact benchmark, not a construction of an absolute shtuka.** Three oriented rank-two integer lattices carrying the same regular operator look identical in every local frame, including at every finite modulus and over the reals. They are globally different, and a small marked integral probe identifies which one is present. This is the failure mode a reconstruction protocol has to distinguish from merely having too few local digits.

[Scholze's discussion of shtukas over Spec Z](https://www.math.uni-bonn.de/people/scholze/Rio.pdf#page=21) motivates the local-to-global direction; the example here uses only integral linear algebra. The class-group mechanism is classical [Latimer–MacDuffee](https://arxiv.org/abs/2205.02094). The contribution here is an explicit test with **determinant-one local gauges**, an exact three-element fiber, and a bounded probe that recovers all three states.

## 1. An exact local transcript

Use the operators
```
T₀ = [ 0  −6 ]     T₊ = [ 0  −3 ]     T₋ = [ 1  −3 ]
     [ 1   1 ]          [ 2   1 ]          [ 2   0 ] .
```
All have trace 1 and determinant 6. Integral linear maps from T₀ to T₊ and T₋ include, respectively,
```
C₊(u,v) = [ u  −3v  ]     C₋(u,v) = [ u  u−3v ]
           [ v  2u+v ]                [ v  2u   ] .
```
They obey T₊C₊=C₊T₀ and T₋C₋=C₋T₀. Their determinants are 2u²±uv+3v². At each prime these two quadratic forms represent 1 in Z_p:

- For p=2, use (u,v)=(0,1) modulo 2 and the odd u-derivative.
- For p=23, use (9,0) modulo 23 and the nonzero u-derivative 36 modulo 23.
- At every other prime, diagonalize the nondegenerate binary form over F_p. For nonzero a,b the sets {a x²} and {1−b y²} each have (p+1)/2 elements, hence intersect. A solution at value 1 has nonzero gradient, so it lifts to Z_p.

These are compatible p-adic lifts, not a fresh gauge picked at each jet. CRT gives determinant-one conjugacy over Z/NZ for **every** N. Over R take v=0,u=1/√2. Consequently all powers and polynomial probes viewed up to these gauges agree. Even replacing T by Tσ does not fix the example in local coefficient extensions where the coefficient-ring Frobenius σ fixes Z_p: the same C_p intertwines the semilinear operators, which are invertible after inverting 6. This is a local one-operator model, not the global moduli, legs, or descent axioms.

## 2. A global distinction visible in norm at most three

For T define Q_T(w)=det(w,Tw). Under determinant-one conjugacy this is an oriented binary quadratic form. The three forms are
```
Q₀(x,y) = x²+xy+6y²
Q₊(x,y) = 2x²+xy+3y²
Q₋(x,y) = 2x²−xy+3y² .
```
Completing the square gives least positive value 1 for Q₀ and 2 for Q₊ and Q₋. The latter both have exactly the two shortest vectors ±e₁. For either choice v of shortest vector choose a least-norm w with det(v,w)=1. Completing the square or substituting w=(m,±1) shows that the optimum is unique, with w=±e₂ and norm 3. The sign of Q(v+w)−Q(v)−Q(w) is + on Q₊ and − on Q₋, independent of the choice of v. Thus the following three-valued read separates the entire fiber:

1. Shortest integral norm 1.
2. Shortest integral norm 2, with positive oriented cross term at the least complement.
3. Shortest integral norm 2, with negative oriented cross term at the least complement.

Q₊ and Q₋ have identical ordinary norm multisets via y↦−y: even the complete **unoriented** norm list cannot replace the oriented probe. Likewise there is no global determinant-one matrix intertwining T₀ with either T₊ or T₋: the three global oriented forms just proved distinct would then agree. The operator T₀ is distinguished by the existence of a short **integral** vector even though determinant-one local gauges exist everywhere.

## 3. This is the whole oriented rank-two fiber

The local trace, determinant and real orientation fix trace 1, determinant 6 and positivity of Q. Write a general T as [[a,b],[c,d]]. Then Q=c x²+(d−a)xy−b y², of discriminant −23. Conversely Q and the trace determine T. Choose a shortest primitive integral vector v and a positive basis complement w; shear w by v until |B|≤A in the resulting coefficients (A,B,C), and C≥A by shortestness. In the equality |B|=A one may choose B≥0. Hence 23=4AC−B²≥3A², so A≤2. For A=1 the reduced coefficients are (1,1,6); for A=2 they are (2,±1,3). They are distinct by the marked probe and all have the required local transcript. No class-number tables are needed.

Equivalently, for ω²−ω+6=0 the lattices are Z[ω], (2,ω), and (2,ω−1), with the indicated orientation of their bases. It is the **integral lattice/ideal class**, not the rational eigenvalue, that the local gauges conceal. A reconstruction system that accepts an agreement check at every place as a full recovery would incorrectly collapse this fiber. A more demanding follow-up is to formulate which global marking of a compatible family of actual local shtukas plays this role; the benchmark only shows the information such a comparison must account for.

## Exact checks

The proof of local solvability is uniform in p. The following independent finite certificate checks the two conjugating matrices at each p^e with p<200 and 1≤e≤8, respecting the same residue lift along each tower, and checks the reduced-form list. Run the snippet inside a JavaScript function body.

```js
const A=[0n,-6n,1n,1n], B=[0n,-3n,2n,1n], C=[1n,-3n,2n,0n];
function require(ok){if(!ok)throw Error("certificate");}
const q=(s,u,v)=>2n*u*u+s*u*v+3n*v*v;
const mat=(s,u,v)=>s===1n?[u,-3n*v,v,2n*u+v]:[u,u-3n*v,v,2n*u];
const mul=([a,b,c,d],[e,f,g,h])=>[a*e+b*g,a*f+b*h,c*e+d*g,c*f+d*h];
const ok=(s,u,v,M)=>{
 const T=mat(s,u,v),X=mul(s===1n?B:C,T),Y=mul(T,A);
 return (T[0]*T[3]-T[1]*T[2]-1n)%M===0n&&X.every((x,i)=>(x-Y[i])%M===0n);
};
const P=[];for(let p=2;p<200;p++)if(!P.some(r=>r*r<=p&&p%r===0))P.push(p);
let checks=0;
for(const p0 of P){
 const p=BigInt(p0);
 for(const s of [1n,-1n]){
  const good=(u,v)=>(q(s,u,v)-1n)%p===0n&&((4n*u+s*v)%p!==0n||(s*u+6n*v)%p!==0n);
  let u,v;outer:for(let a=0n;a<p;a++)for(let b=0n;b<p;b++)if(good(a,b)){[u,v]=[a,b];break outer;}
  require(u!==undefined);let M=p;const fu=(4n*u+s*v)%p!==0n;
  for(let e=1;e<=8;e++){
   require(ok(s,u,v,M));checks++;
   if(e===8)break;
   const N=M*p;let j=0n;
   for(;j<p;j++)if((q(s,u+(fu?M*j:0n),v+(fu?0n:M*j))-1n)%N===0n)break;
   require(j<p);if(fu)u+=M*j;else v+=M*j;M=N;
  }
 }
}
require(checks===736);
const reduced=[];
for(let a=1;a<=2;a++)for(let b=-a;b<=a;b++){
 const c=(23+b*b)/(4*a);
 if(Number.isInteger(c)&&c>=a&&((a!==Math.abs(b)&&a!==c)||b>=0))reduced.push([a,b,c]);
}
require(JSON.stringify(reduced)===JSON.stringify([[1,1,6],[2,-1,3],[2,1,3]]));
return checks;
```
