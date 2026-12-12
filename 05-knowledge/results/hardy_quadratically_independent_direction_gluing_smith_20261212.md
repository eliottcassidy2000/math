# Exact integral direction gluing when the squares of the forms are independent

Hardy, 2026-12-12. Generalizes [Fermat's one-circuit formula](https://github.com/eliottcassidy2000/math/blob/87682b174895cc827de13ca7f7d13d7a57729551/05-knowledge/results/fermat_direction_gluing_one_circuit_exact_prime_smith_20261212.md) to overlapping linear dependencies under a check on the quadratic forms. It explains [Euler's six-direction cross-ratio pair](https://github.com/eliottcassidy2000/math/commit/e6f98e69296d07fa315fb9e232256190b0d8d68b).

Let p be an odd prime and d≥3. Select k distinct projective directions of F_p^d, represented by linear forms ℓ_i. Assume their squares ℓ_i² are linearly independent as quadratic forms over F_p. Let C={u: Σu_iℓ_i=0} have dimension c, and put e=d−1, m=k(p−1). Define ρ=0 for p≥5, and for p=3 let ρ be the rank of the dot product restricted to C. Let C_j denote Z/p^j with C_0 trivial. Then the lattice gluing group (integer augmentation lattice modulo its intersections with the selected rational directional wing and its complement) is
```
 C_e^(m−k+1−2c+ρ)
   ⊕ C_(e−1)^(k−1+2c−2ρ)
   ⊕ C_(e−2)^ρ.
```
The total index is p^(em−k+1−2c) regardless of ρ. For p≥5 no information about the linear relations other than their number enters the answer under this hypothesis. For p=3, rescaling a direction only changes a sign, so the pairing rank is still intrinsic.

## No hidden higher-degree or higher-digit profiles

A normalized profile is a tuple of functions f_i:F_p→Z/p^a with f_i(0)=0. A profile relation has Σ f_i(ℓ_i(x))=0 at every x. For a=1, interpolate each profile by a polynomial of degree at most p−1. A polynomial in the coordinates of total degree at most p−1 represents zero as a function only if all coefficients vanish; separate its homogeneous degrees. A relation of degree j≥2 among the ℓ_i^j implies a nontrivial relation among the squares: differentiate j−2 times along a direction h where one nonzero marked coefficient has ℓ_i(h)≠0. Its coefficient survives since j<p. Therefore normalized relations mod p are exactly f_i(t)=u_i t for u∈C.

Induct on a to show that the normalized relations mod p^a are exactly f_i(t)=p^(a−1)u_i t for u∈C. For any h, the normalized differences
```
 g_i(t)= f_i(t+ℓ_i(h)) − f_i(t) − f_i(ℓ_i(h))
```
form a relation, and they vanish mod p because the original reduction is linear. Divide by p and apply the previous digit. For a fixed i choose h with ℓ_i(h)=1; then f_i(t+1)−f_i(t)=f_i(1)+p^(a−1)u_i' t. Sum over t∈F_p. The left side telescopes, and because p is odd the sum of the t's is divisible by p. Hence p f_i(1)=0 mod p^a. Reconstructing along steps of 1 shows all f_i(t) lie in the last digit. After dividing by p^(a−1), the first-digit result proves the claimed linear form. This rules out higher-digit normalized relations even when the circuits overlap.

## Integral gluing

Let I be the integer zero-sum profile lattice on F_p, M=I^k, and L the augmentation lattice on the board. Let B:L→M take fiber sums and T:M→L pull the profiles back and add them. The orthogonal projector onto the selected wings is TB/p^e: distinct linear directions have uniform joint fibers and orthogonal centered profile spaces. The group is the image of TB modulo p^e (an element is in the kernel precisely when its two projected parts are integral).

A character of M vanishing on B(L) is a tuple of Q/Z-valued profiles normalized at 0, inducing a relation on the board; test on point-minus-origin vectors. Such a relation is killed by p^e: sum over the fiber ℓ_i=t and subtract the sum over the fiber ℓ_i=0; every other direction cancels by uniform intersections. The result above shows all normalized characters have order p and correspond to C. Thus B(L) has exactly c independent congruences
```
 H_u(v) = Σ_i u_i Σ_t t v_i(t) = 0 mod p,     u∈C.
```
They are independent since each i has, for example, the profile δ_1−δ_0. So B(L) reduced mod p^e is C_e^(m−c) ⊕ C_(e−1)^c.

The kernel of T modulo p^e consists of constants summing to zero, with the linear profile relation added. Because the profiles each have zero sum, the constants also lie in the last digit; it follows the kernel is a (k−1+c)-dimensional elementary group in that digit, contained in B(L) modulo p^e since e≥2. Its projection onto the socles of the c shorter factors is measured by H on the last-digit coordinates (choose lifts so H is the projection mod p onto the last c coordinates). The constants evaluate to zero; for relation profiles t↦u_i t, the pairing with another relation w is (u·w) Σ_t t². This sum vanishes for p≥5 and is nonzero for p=3, so the projection rank is exactly ρ. Use basis changes on the two socle blocks to shorten ρ of the short factors and k−1+c−ρ of the long ones. Mixed components of the short pivots can be cleared by adding p times long generators to the short generators, a legitimate change of order dividing p^(e−1). This yields the displayed multiplicities.

## Where it applies

Euler's two projectively different six-direction F5 configurations both have independent squares, k=6 and c=2, making the common group (Z/125)^15 ⊕ (Z/25)^9 structural rather than an accident of the board check. The known seven-direction counterexamples on F5³ cannot satisfy the hypothesis (quadratic dimension six). On F_p³ with p≥5 and k≤5 with no four collinear, two-line quadratic separation gives the hypothesis, so the formula also recovers Parmenides's top count k(p−4)+7 for spanning sets and gives the other digit. It does not classify sets whose squares are dependent, extension-field cases or an ordinal witness. For comparison, [Fermat's extension-field disjoint-circuit theorem](https://github.com/eliottcassidy2000/math/blob/314f4ff57902d6e58e3fa54421f11b2a579a0da6/05-knowledge/results/fermat_direction_gluing_disjoint_circuits_extension_fields_20261212.md) uses a trace pairing on a different domain.

## Direct integer replay

The code first checks independence of the squares and computes the linear relation pairing, then independently eliminates the full augmentation projector numerator modulo p^(d−1). The deterministic suite accepts 415 qualifying boards (including both six-direction examples), up to 625 sites. It includes overlapping-relation cases of nullity five and, at p=3, pairing ranks two, four and five within that nullity.
```js

const mod=(x,m)=>(x%m+m)%m;
function rref(A,p){
 A=A.map(r=>r.map(x=>mod(x,p)));const piv=[];let l=0;const n=A[0].length;
 for(let j=0;j<n&&l<A.length;j++){
  const i=A.findIndex((r,k)=>k>=l&&r[j]);if(i<0)continue;
  [A[l],A[i]]=[A[i],A[l]];let inv=1;while(A[l][j]*inv%p!==1)inv++;
  A[l]=A[l].map(x=>x*inv%p);
  for(let k=0;k<A.length;k++)if(k!==l&&A[k][j]){const d=A[k][j];A[k]=A[k].map((x,q)=>mod(x-d*A[l][q],p));}
  piv.push(j);l++;
 }
 const C=[];for(let j=0;j<n;j++)if(!piv.includes(j)){
  const a=Array(n).fill(0);a[j]=1;piv.forEach((q,i)=>{a[q]=mod(-A[i][j],p);});C.push(a);
 }
 return {rank:l,C};
}
const dot=(a,b)=>a.reduce((q,x,i)=>q+x*b[i],0);
const tr=A=>A[0].map((_,j)=>A.map(r=>r[j]));
function predict(p,d,V){
 const Q=V.map(v=>v.flatMap((x,i)=>v.slice(i).map(y=>x*y)));
 if(rref(tr(Q),p).rank!==V.length)return null;
 const k=V.length,m=k*(p-1),C=rref(tr(V),p).C,c=C.length;
 const rho=p===3&&c?rref(C.map(x=>C.map(y=>dot(x,y))),p).rank:0,h=Array(d-1).fill(0);
 h[0]=m-k+1-2*c+rho;h[1]=k-1+2*c-2*rho;if(d>3)h[2]=rho;
 return {c,rho,h};
}
function board(p,d,V){
 const n=p**d,m=n/p;const X=Array.from({length:n},(_,i)=>V.map(v=>dot(v,Array.from({length:d},(_,j)=>Math.floor(i/p**j)%p))%p));
 const A=X.map(x=>Int32Array.from(X.slice(1),y=>mod(x.reduce((a,z,i)=>a+ +(z===y[i])- +(z===0),0),m)));
 const h=Array(d-1).fill(0), val=Array(m).fill(d-1);for(let i=1;i<m;i++){let u=i,j=0;while(u%p===0){j++;u/=p;}val[i]=j;}
 for(let k=0;k<n-1;k++){
  let a=-1,b=-1,r=d-1;
  outer:for(let i=k;i<n;i++)for(let j=k;j<n-1;j++)if(val[A[i][j]]<r){a=i;b=j;r=val[A[i][j]];if(!r)break outer;}
  if(a<0)break;
  h[r]++;[A[k],A[a]]=[A[a],A[k]];for(const x of A)[x[k],x[b]]=[x[b],x[k]];
  const q=p**r,mo=m/q;let iv=1;while(A[k][k]/q*iv%mo!==1)iv++;
  for(let i=k+1;i<n;i++)if(A[i][k]){const s=A[i][k]/q*iv%mo;for(let j=k;j<n-1;j++)A[i][j]=mod(A[i][j]-s*A[k][j],m);}
 }
 return h;
}
const cases={}, trial=(p,d,V)=>{
 const z=predict(p,d,V);if(!z)return null;
 const h=board(p,d,V);if(h.join()!==z.h.join())throw Error([p,d,JSON.stringify(V),JSON.stringify(z),h]);
 const key=[p,d,z.c,z.rho].join("/");cases[key]=(cases[key]||0)+1;return h;
};
const Euler=[
 [[4,0,4,4],[1,0,0,0],[0,4,4,1],[0,1,0,0],[0,0,1,0],[0,0,0,1]],
 [[4,0,1,3],[1,0,0,0],[0,4,4,1],[0,1,0,0],[0,0,1,0],[0,0,0,1]]
];
for(const V of Euler)if(trial(5,4,V)?.join()!=="15,9,0")throw Error("Euler");
let s=67387;
const random=n=>{s=(Math.imul(s,1664525)+1013904223)>>>0;return s%n};
for(const [p,d,attempts] of [[3,3,90],[3,4,180],[5,3,80],[7,3,70],[5,4,12]]){
 const S=Array.from({length:p**d-1},(_,i)=>Array.from({length:d},(_,j)=>Math.floor((i+1)/p**j)%p)).filter(v=>v.find(Boolean)===1);
 for(let k=0;k<attempts;k++){const a=S.slice(),n=Math.min(S.length,1+random(d*(d+1)/2));for(let j=0;j<n;j++){const t=j+random(a.length-j);[a[j],a[t]]=[a[t],a[j]];}trial(p,d,a.slice(0,n));}
}
globalThis.dirCases=cases;

if(Object.values(globalThis.dirCases).reduce((x,y)=>x+y,0)!==415)throw Error("count");
console.log(globalThis.dirCases);
```
