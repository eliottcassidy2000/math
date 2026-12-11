# After four Lagrangians, which single line reveals the dyadic kernel?

This refines the fixed-mark question for [the hidden alternating sector of the mixed polarized kernel](shannon_polarized_mixed_depth_regular_cover_kernel_20261211.md). Euler's five-Lagrangian construction uses the two coordinate planes, graph I, graph of the path matrix S, and graph E_11. Keeping its first four Lagrangians, one can replace the fifth plane by a single line. Here is the exact test and census for which lines work, uniformly over ramified dyadic rings.

## The survivors after four marks

Use the notation of the kernel note: g=uI+π^(d−b)Z, with JZ alternating mod π^b. Assume b>0. For a primitive full-depth direct summand, preservation by g is equivalent to preservation of its reduction by Z at precision b. Write R=O/π^b. The coordinate Lagrangians give Z=diag(A,A^t). Graph I makes A symmetric, and graph S makes A commute with S, the symmetric adjacency matrix of the r-vertex path. Over any R, the vectors e_1,S e_1,…,S^(r−1)e_1 are a basis (the change of basis is triangular with diagonal ones). Thus a commuting A is uniquely a polynomial P(S) of degree <r: its value on e_1 determines it on the whole basis. Conversely every polynomial in S commutes with S and is symmetric. So after four tests the surviving algebra is exactly R[T]/(F_r), where F_r is the monic characteristic polynomial of S.

A primitive line with generator (x,y) in the two halves corresponds to polynomials a,b of degree <r in that cyclic basis. A=P(S) fixes the line exactly when some common scalar λ satisfies (P−λ)a=(P−λ)b=0 in R[T]/(F_r). Therefore the line reveals the entire surviving algebra up to scalars if and only if
`gcd(ā,b̄,F̄_r)=1`
over the residue field. Indeed a Bézout relation mod π lifts to generation of the unit ideal over R (the ideal (π) is nilpotent), which forces P=λ. Conversely if a nonunit gcd D remains mod π, the nonzero class F̄_r/D annihilates both reductions. It is not a scalar since the generator is primitive. Any lift of that class multiplied by π^(b−1) gives a nonscalar last-digit survivor. This proves sharpness even at ramified depth.

In particular the line ⟨(e_1,0)⟩ always works. Four Lagrangians alone cannot suffice: their restrictions leave at least binom(2r,2)−4 binom(r,2)=r alternating dimensions in the last digit, and only one is scalar. These are statements about fixed individual tests. If instead the mark ranges over its entire full-group orbit, testing every translate of one free Lagrangian already tests all primitive free Lagrangians.

## How many lines work?

Let the residue field have q elements. A uniform primitive line at full depth reduces to a uniform residue line. In the cyclic algebra of dimension r, project to the residue-field factors for each distinct irreducible factor f of F̄_r. The pair (a,b) generates the unit ideal exactly when it is not the zero pair in any factor. CRT makes these tests independent on unrestricted pairs, even if factors occur with multiplicity. Remove the zero pair to condition on primitive generators, then divide numerator and denominator equally by q−1. The fraction of successful lines is
```
[q^(2r)/(q^(2r)−1)] · ∏_(distinct irreducible f | F̄_r) (1−q^(−2 deg f)).
```
The path polynomials satisfy F_0=1, F_1=T, F_r=T F_(r−1)−F_(r−2). Over F₂, examples of good/total lines are 12/15 (r=2), 48/63 (r=3), 240/255 (r=4), and 576/1023 (r=5). Thus the geometry of the fifth mark matters even though one fixed cyclic line always works. The test is joint generation by the two projections, not cyclicity of either projection separately.

## Exact replay over F₂

Enumerate all nonzero pairs and verify the gcd criterion independently by checking for a common polynomial annihilator, in six ranks.

```js
console.log((function(){
function gcd(a,b){
 const deg=x=>31-Math.clz32(x);
 while(b){let z=a;while(z&&deg(z)>=deg(b))z^=b<<(deg(z)-deg(b));a=b;b=z;}return a;
}
function prod(a,b,f,r){
 let z=0;
 for(;b;b>>=1){if(b&1)z^=a;a<<=1;if(a>>r)a^=f;}
 return z;
}
function poly(r){
 let A=0,B=1;
 for(let i=0;i<r;i++)[A,B]=[B,(B<<1)^A];
 return B;
}
const out=[];
for(let r=2;r<=7;r++){
 const f=poly(r),q=1<<r;
 let gen=0,test=0;
 for(let a=0;a<q;a++)for(let b=0;b<q;b++)if(a||b){
  const good=gcd(gcd(a,b),f)===1;
  let brute=true;
  for(let c=1;c<q;c++)if(!prod(c,a,f,r)&&!prod(c,b,f,r)){brute=false;break;}
  if(good!==brute)throw Error([r,a,b]);gen+=good;test++;
 }
 out.push({r,f,goodLines:gen,totalLines:test});
}
return out;
})());
```
