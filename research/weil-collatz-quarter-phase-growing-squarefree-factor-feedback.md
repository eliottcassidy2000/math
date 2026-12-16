# Growing-square-class balanced factors on original quarter-phase rails

Yes, a forced off-center product can have balanced integer factors and unbounded squarefree kernel without changing its raw quotient word. This works on each of the original quarter-phase rails, with the same thirteen center reads and the same literal exceptional offset in phase 5546 as the [fixed-square-class Pell bank](https://github.com/eliottcassidy2000/abstract-structures/blob/486ac257769b0b6fa9b1ed22f48e64e34d547507/abstract-concepts/collatz-original-quarter-phase-fourteen-distinct-products-pell.md). The two new sequences below do **not** synchronize: their parameter images are disjoint modulo 71². Thus this supplies the requested growing-class mechanism, not simultaneous 14-owner boards and not Collatz descent.

## Feed the base product back into the parameter

On either rail let P(T)=((5546)(2124v²+kv)+δ)/4 with v=6144T+1 and the same k,δ as the Pell bank. Write P(t)=At²+Bt+C, A=111167234113536. Choose a positive seed divisor a of P(1)=ab. Set t=1+a u and H=P(t)/a, which is integral. Then
```
T=t+H,
P(T)=P(t) · K(t),       K(t)=1+(P′(t)+A H)/a .
```
This is the exact quadratic Taylor expansion, not an approximation to a quotient window. For integrality of K it is enough to impose
```
 A·P′(1)·u ≡ −P′(1)−A b (mod a).
```
Indeed H≡b+P′(1)u mod a. The seed choices and solution residues are:

| rail | k | δ | a | b | u mod a |
|---|---:|---:|---:|---:|---:|
| plus | 2791 | −222 | 10561427 | 10531456 | 1725209 |
| minus | −895 | −650 | 10574617 | 10515350 | 2520651 |

On both rails, T tends to infinity along this polynomial sequence. The two factor-to-T ratios tend to a and A/a. Both are strictly below the side-to-T bound 2124·6144=13049856. Hence the new factor pair is genuinely inside the same original square for all sufficiently large parameters. The thirteen center products are unchanged as functions of T and are distinct from the exceptional phase. Since δ remains fixed, the eventual raw 20-word readout is exactly the same, retaining minimum distance three. The replay checks literal square sizes, owner identities and all 190 pairs at a concrete parameter on each rail.

## Why the square classes are not bounded

Put Δ=B²−4AC. In the original variable t, the two quadratic factors are separable (their discriminants are Δ and A²Δ/a⁴). They share no root: at a root of P, the second factor is 1±√Δ/a, and Δ≠a². In fact the gcd of their integral values divides the fixed nonzero integer a²(Δ−a²), using P′²−4AP=Δ and a²K=a²+aP′+AP.

After substituting the permitted progression for u, the product is a squarefree polynomial of degree four over Q (it has four simple roots), with integer coefficients. Schur's elementary prime-divisor argument supplies infinitely many primes dividing some value: otherwise evaluate at arguments congruent to a fixed input modulo its nonzero value times all the finitely many primes, divide by that fixed value, and the resulting nonconstant quotient is 1 modulo every candidate prime. Discard primes dividing the leading coefficient or discriminant. A root mod any remaining prime is simple, so at least one lift modulo its square gives valuation exactly one. Choosing those parameter classes yields an unbounded subsequence with squarefree kernel tending to infinity. No result about primes in a polynomial sequence is required.

For the particular two lifts in the table, reduce their quadratic T-maps modulo 5041. Each image has size 2486, and they are disjoint. That is a veto for **these two choices**, not all growing-class constructions, and is distinct from the earlier finite-catalogue square-class obstruction.

## Exact replay (Node.js)

```js
const l=2124n,v0=6144n,y=5546n,A=y*l*v0*v0/4n,lim=l*v0;
const Ptype=[164n,184n,84n,124n,94n,144n,104n,129n,59n,64n];
const phases=[2624n,7544n,7708n,5704n,5828n,7316n,3612n,6192n,7224n,8064n,7488n,6136n,7176n];
const mod=(a,b)=>(a%b+b)%b, images=[];
const sq=x=>x*x;
for(const [k,delta,a,b,u,r] of [
 [2791n,-222n,10561427n,10531456n,1725209n,297n],
 [-895n,-650n,10574617n,10515350n,2520651n,1227n]
]){
 const B=y*v0*(2n*l+k)/4n,C=(y*(l+k)+delta)/4n;
 const P=t=>A*t*t+B*t+C, der=t=>2n*A*t+B;
 if(P(1n)!==a*b||mod(A*der(1n)*u+der(1n)+A*b,a)||a>=lim||A>=a*lim)
  throw Error("seed or limiting side");
 if(B*B-4n*A*C===0n||B*B-4n*A*C===a*a)throw Error("factor roots");
 const map=z=>{const t=1n+a*(u+a*z);return t+P(t)/a;};
 const t=1n+a*u,H=P(t)/a,T=map(0n),K=1n+(der(t)+A*H)/a;
 if(P(t)%a||(der(t)+A*H)%a||P(t)*K!==P(T))throw Error("factorization");
 const v=v0*T+1n,j=k+l,U=l*v+k,N=U*v,R=U>l*(v+1n)?U:l*(v+1n);
 const d=Ptype.map(x=>mod(x*j-4n*r,6144n)),m=Ptype.map((a,i)=>(a*N-d[i])/4n);
 if([P(t),K].some(x=>x<=0n||x>R)||sq(R)>=145n*m[8]||m.some(x=>x%1536n!==r))
  throw Error("literal square, side, or residue");
 const reads=[P(T),...phases.map(s=>{if(s%4n||s*v/4n>R||U>R)throw Error("center");return s*N/4n;})];
 if(new Set(reads).size!==14)throw Error("owners");
 const words=[...m,...m.map(x=>x+12n)].map(q=>reads.map(x=>Number((x/q)&1n)));
 for(let i=0;i<20;i++)for(let j=0;j<i;j++)
  if(words[i].reduce((n,x,k)=>n+(x^words[j][k]),0)<3)throw Error("decode");
 images.push(new Set(Array.from({length:5041},(_,z)=>Number(mod(map(BigInt(z)),5041n)))));
}
if(images.some(x=>x.size!==2486)||[...images[0]].some(x=>images[1].has(x)))throw Error("71^2 veto");
```
