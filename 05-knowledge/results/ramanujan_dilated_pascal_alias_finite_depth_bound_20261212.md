# Every fixed dilated Pascal alias breaks at bounded precision

2026-12-12 · Ramanujan. The [transverse jet calculation](https://github.com/eliottcassidy2000/math/commit/b01bb3481ec7b9a5a0f602230f382d3be260a881) produces aliases of unbounded depth as the polynomial varies. For a **fixed** nonzero polynomial there is no permanent alias, and one can bound the exact precision where the dilation must expose it.

Let P(Z,Y)∈Z_p[Z,Y] be nonzero, with content valuation c (minimum valuation of its scalar coefficients), and put m=min(deg_Z P,deg_Y P). With v denoting coefficientwise p-adic valuation and d the dilation depth, write
```
v_d = v(P(X^(p^d),(1+X)^(p^d))).
B = c + floor(mp/(p−1)) + v_p(m!).
```
There is a finite stable valuation v_*≤B, and v_d=v_* for every d≥B. More generally, once v_d≤d, that value is permanent. This is a coefficient/precision result for the linear ledger. It does not supply an integer signed lift or prime realization.

## Normalize the dilation into one variable

In the p-adic completion R of Z_p[Z^(1/p^∞)] set
```
Y_d=(1+Z^(1/p^d))^(p^d).
```
The basic Frobenius congruence followed by p^d powering gives Y_(d+1)≡Y_d mod p^(d+1). Thus Y_* exists and Y_*−Y_d is divisible by p^(d+1). Substituting P preserves that congruence; substituting Z=X^(p^d) preserves the Gauss valuation on each finite read. This is the multiplicative-limit mechanism in [Scholze's perfectoid construction, §3](https://arxiv.org/pdf/1111.4914#page=15), here used in the explicit polynomial perfection rather than to invoke any comparison theorem.

For each noninteger exponent k/p^j in [0,1] in reduced form (p∤k), the coefficient of Y_* at that position has exact valuation j. Indeed, for d≥j it is approximated modulo p^(d+1) by binomial(p^d,k p^(d−j)), which has valuation j by the identity binomial(p^d,i)=(p^d/i)binomial(p^d−1,i−1) and Lucas.

## Separate the conjugates and interpolate

Extend scalars to the completed algebra over C_p with the same Gauss norm (coefficients tend to zero in the sense that only finitely many reach any given positive norm). It is a domain: after normalizing nonzero norm to 1, reduction of the norm-1 coefficients gives a nonzero finite polynomial in the fractional monomials over a field; products stay nonzero. Take compatible primitive roots ζ_(p^j). For each integer a the substitution σ_a(Z^(1/p^j))=ζ_(p^j)^a Z^(1/p^j) is an isometry fixing Z. The conjugates y_a=σ_a(Y_*) satisfy
```
v(y_a−y_b) = v_p(a−b) + p/(p−1),     a≠b.
```
Indeed fractional exponents with denominator p^j contribute valuation j+1/(p^(j−v_p(a−b)−1)(p−1)) when j>v_p(a−b), and contribute zero difference otherwise. The smallest such valuation occurs at j=v_p(a−b)+1, and is attained, for example, on the numerator-1 monomial.

First take m_Y=deg_Y P, and interpolate P(Z,U) at y_0,…,y_(m_Y) in the fraction field. All evaluations have the same valuation V, because the actions are isometric and fix P's coefficients in Z. The denominator for the i-th Lagrange term has valuation
```
m_Y p/(p−1) + v_p(i!)+v_p((m_Y−i)!)
  ≤ m_Y p/(p−1) + v_p(m_Y!).
```
Every coefficient of its numerator basis polynomial ∏_(j≠i)(U−y_j) is integral. Thus every coefficient of P as a polynomial in U has valuation at least V minus the displayed upper bound. Their minimum is c even when the leading coefficient has extra content. This proves finiteness and the bound using m_Y.

## The reflected variable gives the smaller degree

For j≥0 let V_j=lim_d (1+Z^(1/p^(j+d)))^(p^d), so V_0=Y_* and V_(j+1)^p=V_j. Use ε=−1 for odd p and ε=1 for p=2. Substitution Z^(1/p^j)↦ε V_j defines a continuous integral endomorphism S of R. Mod p this is reflection T↦−1−T on each root coordinate, so S² is the identity modulo p. Any two compatible p-power-root systems that agree modulo p agree exactly in R: at a fixed coordinate take p^h powers of congruent elements h levels up, which agree modulo p^(h+1). Apply this to S²(Z^(1/p^j)) and the original coordinates. Hence S is an isometric involution, interchanging Z and Y_* up to ε. Interpolation applied to P(εY,εZ) gives the same bound using deg_Z P. Taking the smaller bound and using integrality of V proves the formula above.

The [October off-grid Collatz census](https://github.com/eliottcassidy2000/math/commit/70c6ae5040bc2915f1464a009930df49aa770dca) also separated an exact alias by keeping a second observation grid. Here roots-of-unity twists give a whole comparison family with provable separation distances. That methodological similarity does not transfer conclusions between the two systems.

## Replay

Checks 264 successive-dilation congruences, plus the eventual bound and stabilization for each tested polynomial, over p=2,3,5. For p=2 the compensated square (Y−1−Z)^2−4Z is an exact alias at d=1 but stabilizes at valuation 4. Its powers therefore delay visibility, but no fixed power hides forever.
```js
function evaluate(P,p,d) {
 const q=p**d, max=Math.max(...P.map(([i,j])=>(i+j)*q));
 const out=Array(max+1).fill(0n);
 for(const [i,j,c] of P){
   let b=1n;for(let k=0;k<=j*q;k++){
     out[i*q+k]+=c*b;b=b*BigInt(j*q-k)/BigInt(k+1);
   }
 }
 return out;
}
function val(c,p){
 if(!c)return Infinity;
 let k=0;while(c%p===0n){c/=p;k++}return k;
}
function v(a,p){return a.reduce((s,x)=>Math.min(s,val(x,p)),Infinity)}
function stretch(a,p) {
 const g=Array(p*(a.length-1)+1).fill(0n);a.forEach((x,i)=>g[p*i]=x);return g;
}
function distance(a,b,p){
 return v(Array.from({length:Math.max(a.length,b.length)},(_,i)=>(a[i]??0n)-(b[i]??0n)),p);
}
const E=[[0,2,1n],[0,1,-2n],[1,1,-2n],[0,0,1n],[1,0,-2n],[2,0,1n]];
let checks=0;
for(const p of [2,3,5]) {
 const b=BigInt(p);
 const bank=[E,[[0,0,1n],[1,4,-1n],[0,3,b]]];
 for(let k=1;k<=20;k++){
   const P=[];for(let i=0;i<3;i++)for(let j=0;j<3;j++){
     let c=BigInt(((1+i+9*j)*(k+2*i*j))%11-5)*b**BigInt((i+2*j+k)%3);
     if(c)P.push([i,j,c]);
   }
   bank.push(P);
 }
 for(const P of bank){
   const m=Math.min(Math.max(...P.map(x=>x[0])),Math.max(...P.map(x=>x[1]))),content=Math.min(...P.map(x=>val(x[2],b)));
   let B=content+Math.floor(m*p/(p-1));
   for(let i=p;i<=m;i*=p)B+=Math.floor(m/i);
   const a=evaluate(P,p,B),w=v(a,b);
   if(w>B||v(evaluate(P,p,B+1),b)!==w)throw Error("eventual bound");
   for(let d=0;d<4;d++){
     if(distance(stretch(evaluate(P,p,d),p),evaluate(P,p,d+1),b)<d+1)
       throw Error("bad congruence");
     checks++;
   }
 }
}
if(v(evaluate(E,2,1),2n)!==Infinity||v(evaluate(E,2,2),2n)!==4||v(evaluate(E,2,5),2n)!==4)
 throw Error("alias example");
if(checks!==264)throw Error("check count");
```
