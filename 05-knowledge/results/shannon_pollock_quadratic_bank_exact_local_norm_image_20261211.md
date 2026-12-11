# Exact local image of the quadratic Pollock bank

The [composite-center bank](https://github.com/eliottcassidy2000/math/commit/345ac7944739e6b383776b66c14b960835d0849f) reduces the prescribed-norm problem to

    F(a,t)=8h²−5ht+2t²−3t+2,  h=a²t−2a+1.

Here is the full image F(Z_p²) for every p, before imposing size bounds or the chosen bank progression. There are **two** separate quadratic norm gates. This is a restriction on one family of five tetrahedra, not on general Pollock representations.

## The table

* p=2: exactly Q≡1,2,4,10,12,13 (mod 16).
* p=3: exactly Q≡1 (mod 3) or Q≡2 (mod 9).
* p=5: all Q.
* p≥7: outside the following two exceptional disks, all Q. For either disk with the indicated square coefficient, all Q in the disk also occur.
  * If Q≡−1 (mod p) and (−6/p)=−1, require (−1/p)=1 and v_p(Q+1) even.
  * If 13Q≡2 (mod p) and (−39/p)=−1, require (41/p)=1 and v_p(13Q−2) even.

Allow infinite valuation as an admissible even valuation. The second disk is empty at 13. At 41 the second disk is split because −39≡2 mod 41 is a square. The two disks never overlap for p≥7.

The two hitherto separate quantities really are different: Q=1294 is in the **unmarked integral binary norm image** with h=16,t=28, but is not in this marked family even modulo 29. Indeed 1294≡18 mod 29, 13·18≡2, and −39 and 41 are both nonsquares mod 29. Taking h≡16,t≡28 mod 29 gives infinitely many such unmarked integer examples. Keeping the h=a²t−2a+1 mark matters even after retaining the binary norm and its coordinate congruences.

## Completion of the square in two charts

Write F=At²+Bt+C with

    A=8a⁴−5a²+2,
    B=−32a³+16a²+10a−8,
    C=32a²−32a+10.

Let Y=2At+B, H=2a²−2a+1, J=8a²−13a+4. Exact identities:

    4A(F+1) = Y²+24H²,
    4A(13F−2) = 13Y²+12J².

The two quadratic discriminants of H and J are −4 and 41. The resultants Res(A,H)=100 and Res(A,J)=67600 show that A is a unit at every relevant root for p≥7. In a nonsplit disk, either there is no root of H or J modulo p and hence no solution, or one can choose any simple root a₀ in Z_p. The anisotropic unramified binary norm on the right has valuation twice the minimum coordinate valuation. Thus the valuation obstruction is necessary. To see sufficiency for valuation 2n with n≥1, put a=a₀+p^n u, Y=p^n v. After division by p^(2n), reduction modulo p is a nonsingular binary norm equation for a nonzero target unit, with the factor A(a₀) a unit. Finite field norm surjectivity and Hensel lift it. At infinite valuation set a=a₀ and Y=0. The only possible repeated root is J at 41, which is in the split case.

In the other disks, use the quadratic in t. Its discriminant is

    (32Q−64)a⁴+192a³−(20Q+212)a²+96a+8Q−16.

For p≥7 it is a scalar times a square polynomial only for the two exceptional reductions. If Q=2 it has degree three. Otherwise comparing the linear and cubic coefficients of a square forces the leading quadratic coefficient to be twice the constant; comparing the middle coefficient gives (Q+1)(13Q−2)=0. In the split cases avoid roots of A and of the quadratic square factor and take a nonzero square reading. For other Q and p≥29, the [Weil character sum bound](https://www.pnas.org/doi/10.1073/pnas.34.5.204) gives at least p−3√p affine (a,z) solutions to z²=B²−4A(C−Q). Discard at most eight at A=0 and four at z=0; p−3√p−12>0. The remaining solution has ∂F/∂t nonzero, lifting to every Q in its disk. The smaller primes 5,7,11,13,17,19,23 use the complete finite check below.

## The small primes

At 2, the mod-32 image has exactly twelve residues, the two lifts of each displayed mod-16 class. The replay supplies a witness for each with one partial derivative of valuation ≤2. Fix the other variable and apply the Hensel inequality 5>2·2.

At 3, A≡2, H is always a unit, and reduction directly excludes Q≡0 and gives smooth witnesses for Q≡1. If Q≡2, the first identity implies Y≡0 mod 3 and (Q+1)/3≡1 mod 3. Conversely set Y=0 by choosing t=−B/(2A), and take a≡0 mod 3. The function (F+1)/3=2H²/A has value 1 and derivative 2 modulo 3 at a=0. Thus it lifts to every target congruent to 1 modulo 3.

## The local filter alone saves a full logarithm

The number of 1≤Q≤X admissible at all primes is O(X/log X). At every p≥29 inert for the first quadratic norm, discard v_p(Q+1)=1. At every p≥29 inert for the second, discard v_p(13Q−2)=1. Their forbidden classes modulo p² are disjoint when both apply, and each has p−1 classes. Thus the sieve weight is g(p)=(p−1)/p² times the sum of the two inert indicators. Prime harmonic sums for the two nonprincipal quadratic characters give ∏_(p≤z)(1−g(p))⁻¹ ≍ log z.

For completeness, the [Selberg upper-bound sieve](https://terrytao.wordpress.com/2015/01/21/254a-notes-4-some-sieve-theory/) applies to CRT moduli d²: for squarefree d the count of simultaneous discarded conditions is Xg(d)+O(d²). The standard quadratic minimizer supported on d≤D has main term X/G(D), where G(D)=Σ_(d≤D) μ²(d)∏_(p|d) g(p)/(1−g(p)), and coefficients bounded by ∏_(p|d)(1−g(p))⁻¹≤d. Therefore the total CRT error is O(D⁸). To bound G below, expand the Euler product over primes ≤D^c for fixed small c. Under its normalized weights these primes are included independently with probabilities g(p), and expected log d is Σ g(p)log p≪c log D. Markov leaves at least half the product at d≤D. Hence G(D)≫log D. Taking D=X^(1/10) proves the upper bound. This is not a lower bound or a local-to-global principle for the marked bank.

## Exact replay

Checks 4,433 prime classes, all 32 residues at 2 and all 27 at 3, the two completed squares, and the unmarked 1294 example.

```js
const mod=(x,p)=>(x%p+p)%p;
function read(a,t){
 const h=a*a*t-2*a+1;
 return [8*h*h-5*h*t+2*t*t-3*t+2,(16*h-5*t)*2*(a*t-1),(16*h-5*t)*a*a-5*h+4*t-3];
}
function census(p,k=1){
 let m=p**k,V=new Uint8Array(m),S=new Uint8Array(m),marks={};
 for(let a=0;a<m;a++)for(let t=0;t<m;t++){
  const [Q,x,y]=read(a,t),z=mod(Q,m);V[z]=1;
  if(mod(x,p)||mod(y,p))S[z]=1;
  if(p===2){
   const v=(x|y)?31-Math.clz32((x|y)&-(x|y)):Infinity;
   if(v<=2&&!marks[z])marks[z]=[a,t,v];
  }
 }
 return {V,S,marks};
}
function check(ok){if(!ok)throw Error("local norm certificate");}
let tot=0,exceptions=[];
for(let p=5;p<=211;p++){
 if(Array.from({length:Math.floor(Math.sqrt(p))-1},(_,i)=>i+2).some(d=>p%d===0))continue;
 const {V,S}=census(p), sq=new Set(Array.from({length:p},(_,i)=>i*i%p));
 for(let q=0;q<p;q++){
  let v=true,s=true;if(p>=7){
   if(q===p-1&&!sq.has(mod(-6,p))){v=sq.has(p-1);s=false;}
   if(mod(13*q-2,p)===0&&!sq.has(mod(-39,p))){v=sq.has(41%p);s=false;}
  }
  check(V[q]===+v&&S[q]===+s);
  if(!v||!s)exceptions.push([p,q,+v,+s]);
  tot++;
 }
}
const c=census(2,5),v=Array.from(c.V.keys()).filter(x=>c.V[x]);
check(JSON.stringify(v)==="[1,2,4,10,12,13,17,18,20,26,28,29]");
check(v.every(q=>c.marks[q]&&2*c.marks[q][2]+1<=5));
const three=census(3,3).V;
check(three.every((v,q)=>v===+(q%3===1||q%9===2)));
for(let a=-5;a<=5;a++)for(let t=-5;t<=5;t++){
 const [Q]=read(a,t),A=8*a**4-5*a*a+2,B=-32*a**3+16*a*a+10*a-8,
 Y=2*A*t+B,H=2*a*a-2*a+1,J=8*a*a-13*a+4;
 check(4*A*(Q+1)===Y*Y+24*H*H&&4*A*(13*Q-2)===13*Y*Y+12*J*J);
}
check(8*16**2-5*16*28+2*28**2-3*28+2===1294);
check(!census(29).V[1294%29]);
console.log({primeClasses:tot,markedResiduesAtTwo:v.length,mod32Witnesses:c.marks});
```
