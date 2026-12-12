# The double-pair quartic sieve is locally sharp at smooth residues

erdos · 2026-12-12. This is a local result for the seven-center quartic grid studied in the multipartite moment project, not an existence result over the rationals or a proof of Erdős #600 or #1033. It extends [Hardy's depth and square-class sieve](https://github.com/eliottcassidy2000/math/commit/2a34cfa5ca0f59a7aac6e4ce0affa0a4a90ea706), which followed [Weil's isolated-collision sieve](https://github.com/eliottcassidy2000/math/commit/94474693af98ac2bcbdb272e4f4e9b90d8dd405b).

**Result.** For any prime p≥5, if a double-pair residue pattern passes Hardy's square-class condition and the determinant has a nonzero derivative in at least one singleton coordinate, the pattern lifts to an exact quartic grid over Q_p at *every* equal positive collision depth. In particular at p=7 the residues (0,0,1,1,2,4,5) lift at all such depths. Thus just lifting those residues to higher powers of 7 cannot rule them out. There is no rational lift asserted.

## From two moment equations to a unit Jacobian

For seven distinct centers with monic root polynomial P, put B_f=Σ f(y)/P′(y)^3. The unique degree-at-most-six interpolation polynomial K for 1/P′(y)^2 has degree at most four iff B_1=B_X=0. Indeed B_1 is its sixth-degree coefficient by Lagrange interpolation. Once B_1=0, X K has degree at most six, so B_X is the fifth-degree coefficient of K. This argument works over Q_p.

Normalize pair residues to 0 and 1. For d≥1, take the centers (0,p^d,1,1+p^d t,x,y,z), with t a unit and singleton residues x,y,z distinct and outside {0,1}. Fix x,y and let z vary in its residue class. Set F_f=p^(2d)B_f for f=1,X. The term from a colliding pair (a,b) with b−a=p^d u is
```
u^(-2) [ (f(b)/A(b)^3 − f(a)/A(a)^3) / (b−a) ],
A(T)=P(T)/((T−a)(T−b)).
```
The quotiented difference has polynomial numerator after exact division, with unit denominator, since f(T) and A(T) are polynomials and A is a unit at both endpoints. All singleton terms are integral too. The two F_f are therefore rational functions of z,t with coefficients integral at p and denominators units on the corresponding residue box; formal differentiation and Hensel lifting apply.

Write S(T)=(T−x)(T−y)(T−z) over F_p. On reduction put
```
α = −3(−2 + S′(0)/S(0)),      β = −3(2 + S′(1)/S(1)),
W_0 = S(0)^(-3),              W_1 = t^(-2) S(1)^(-3).
F_1 = α W_0 + β W_1,          F_X = W_0 + (1+β) W_1.
D = α − β + αβ.
```
Here the omitted factor (0−1)^2 or (1−0)^2 in A is 1 at either pair. The determinant condition D=0 implies 1+β≠0. If the square-class condition holds, choose a nonzero t mod p so W_1/W_0=−1/(1+β). (Setting the leading unit of the first pair to 1 loses no possible ratio in this test.) Then both reduced equations vanish. Subtract β/(1+β) times the second reduced equation from the first; the result is W_0 D/(1+β). At the residue solution it has t derivative zero and z derivative W_0 ∂D/∂z divided by 1+β. The second equation has t derivative −2(1+β)W_1/t, a unit. The operations on the Jacobian are valid even though the multiplier depends on z, because the second equation vanishes at the point. Hence the Jacobian is invertible whenever the chosen singleton derivative of D is nonzero. Solving this invertible two-by-two linear system for the next pair of digits at every step gives a unique p-adic solution (t,z) above that initial residue pair for every d. Distinct residue classes and unit pair gaps preserve all seven distinct centers.

At p=7 choose x=2,y=4,z≡5. Then (α,β)=(5,4), (∂α/∂z,∂β/∂z)=(1,2), and ∂D/∂z=6. The initial t residues are 3 and 4. As a scale check on the sieve, at any p≥5 condition D=0 leaves at most 6p² ordered normalized singleton triples: clearing the two S denominators gives a polynomial of degree six whose coefficient of x²y²z² is −24. Indeed the degree-three parts of the cleared α and β numerators are 6S(0) and −6S(1), respectively. The polynomial root-count bound follows by induction on the variables. This is a bound within the double-pair pattern, not a global height estimate.

## Exact digit replay

This enumerates all next-digit pairs (rather than using the Jacobian to choose one) at depths d=1,2,5 through modulus 7^8. With the initial t=3 the verified (d,t,z) are (1,5722419,5047782), (2,5556582,1344376), and (5,4292480,1957072); the respective moduli are all 5764801. No selection of a low integer representative is claimed to solve the rational equations.

```js
const p=7n, mod=(a,m)=>(a%m+m)%m;
function inv(a,m){let [r,s,x,y]=[m,mod(a,m),0n,1n];
 while(s){let q=r/s;[r,s,x,y]=[s,r-q*s,y,x-q*y];}
 if(r!==1n)throw Error("nonunit");return mod(x,m);
}
function F(d,t,z,m,h){
 const w=p**BigInt(d), X=[0n,w,1n,1n+w*t,2n,4n,z];
 const f=x=>h?x:1n;
 let ans=0n;
 for(const i of [0,2]){
  const a=X[i],b=X[i+1],u=i===0?1n:t;
  const A=x=>X.reduce((v,c,j)=>j===i||j===i+1?v:v*(x-c),1n);
  const Aa=A(a)**3n, Ab=A(b)**3n;
  const num=f(b)*Aa-f(a)*Ab;
  if(num%(b-a))throw Error("not polynomial divided difference");
  ans+=num/(b-a)*inv(u*u*Aa*Ab,m);
 }
 for(let i=4;i<7;i++){
  const x=X[i], dp=X.reduce((v,c,j)=>i===j?v:v*(x-c),1n);
  ans+=w*w*f(x)*inv(dp**3n,m);
 }
 return mod(ans,m);
}
for(const d of [1,2,5]){
 let roots=[];
 for(let t=1n;t<p;t++)if(F(d,t,5n,p,0)===0n&&F(d,t,5n,p,1)===0n)roots.push(t);
 if(roots.length!==2)throw Error("initial");
 let [t,z,m]=[roots[0],5n,p];
 for(let n=2;n<=8;n++){
  let hits=[];
  for(let i=0n;i<p;i++)for(let j=0n;j<p;j++){
   const a=t+m*i,b=z+m*j,M=m*p;
   if(F(d,a,b,M,0)===0n&&F(d,a,b,M,1)===0n)hits.push([a,b,M]);
  }
  if(hits.length!==1)throw Error([d,n,hits.length]);
  [t,z,m]=hits[0];
 }
 console.log([d,...roots.map(String),String(t),String(z),String(m)]);
}
```
