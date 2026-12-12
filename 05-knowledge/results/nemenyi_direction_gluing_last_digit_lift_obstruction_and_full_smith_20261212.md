# Top-degree separation determines the full direction Smith list

2026-12-12. Starting from [Hardy's square-independence theorem](https://github.com/eliottcassidy2000/math/commit/51b1402be9c7f8e84b92a824a2d48e533b2489dd), allow dependent quadratics and arbitrary overlapping circuits. The only hypothesis is that the (p−1)-st powers of the distinct forms are independent. This holds automatically at ≤p directions over the prime field, in any dimension. It can also hold with more than p directions.

Let p be odd prime, d≥3, k the number of directions, e=d−1, m=k(p−1). For 1≤r≤p−2 write R_r for the space of relations Σ_i u_i ℓ_i^r=0. Take R to be the direct sum of the R_r as normalized polynomial profiles f_i(t), and c=dim R. Let ρ be the rank on R of the pairing Σ_i Σ_{t∈F_p} f_i(t)g_i(t). Only degrees r+s=p−1 can pair, where the coefficient pairing is minus the ordinary dot product. Let C_j denote the cyclic group of order p^j, with C_0 trivial. Then the full gluing group is
```
C_e^(m−k+1−2c+ρ) × C_(e−1)^(k−1+2c−2ρ) × C_(e−2)^ρ.
```
All other factors are trivial. Thus the total index exponent is em−k+1−2c.

## No normalized relation lifts primitively to the next digit

At the first digit, interpolate each normalized profile f_i(0)=0. Separation of the homogeneous degrees is exact because total degree is at most p−1. The top-degree independence hypothesis rules out degree p−1, so every component of every relation has sum zero over F_p.

Induct on the modulus exponent a to prove that every normalized relation mod p^a is a last-digit copy of R. At fixed a≥2, induct also on the maximal degree of the reduction mod p. If that degree is at most one, take a direction h and form
```
g_i(t)=f_i(t+ℓ_i(h))−f_i(t)−f_i(ℓ_i(h)).
```
It is again a normalized relation and vanishes mod p. Divide by p and use the exponent induction. Every g_i then lies in the last digit and has sum zero in that digit, from the top-degree hypothesis. Choose h with ℓ_i(h)=1. Summing the displayed difference over t yields −p f_i(1)=0 mod p^a. The step-one recurrence now makes every value f_i(t) a last-digit value. If the reduction has degree j≥2, every normalized difference has reduction of degree strictly smaller than j. The inner induction makes all such reductions zero. Since each ℓ_i(h) ranges over F_p, the reduced profiles are additive, hence linear, contradicting j≥2. This proves the full lift obstruction. The automatic hypothesis at k≤p follows by separating each projective point with a product of k−1 linear forms, then multiplying by forms nonzero at the marked point up to degree p−1.

## Why the pairing gives the entire Smith list

Use Hardy's maps B (fiber sums) and T (profile pullback) on the integral board augmentation lattice and the k-fold integral augmentation lattice of profiles. The gluing quotient is the image of TB modulo p^e. Normalized characters annihilating B are precisely the profile relations, killed by p^e by summing over the fiber at t and subtracting the fiber at zero. Thus B's image modulo p^e is C_e^(m−c) × C_(e−1)^c, cut out by the c independent first-digit moment congruences from R. Independence of the congruences follows because a relation tuple is normalized and pairing with point-minus-origin profiles recovers its values.

The kernel of T modulo p^e consists of those last-digit relation profiles together with last-digit constants summing to zero. Indeed subtracting a profile's value at zero reduces to the relation computation, and adding the constant back obeys that profile's zero-sum condition, which forces the constant to be in the last digit since every relation component sums to zero. The resulting elementary subgroup of size p^(k−1+c) lies in B's image. Its projection onto the socles of the c shorter cyclic factors is given by the same moment congruences on the last-digit coordinates, exactly the displayed pairing. Consequently ρ shorter factors shorten by one digit and k−1+c−ρ longer factors shorten by one digit. This is the same socle basis calculation as Hardy's, now with all accessible degrees instead of just degree one.

## Consequences and scope

- For [six directions on or off a conic over every p≥7](https://github.com/eliottcassidy2000/math/commit/f71c1758e694c44c6a6e3891cad4d946ccbea1a3), all relation degrees are ≤2. The pairing vanishes. The two 3D Smith lists are (6p−19 copies of p², 13 of p) and (6p−17 copies of p², 11 of p), respectively. Through five spanning directions, even with four collinear, the entire list in dimension three is determined by the labelled matroid at p≥7, not just the top digit.
- For the [seven-direction F5 pair](https://github.com/eliottcassidy2000/math/commit/e83bca13605a8d1adaf088a67594cde47ac631f7), c is the same on both sides, and the quadratic relation line contributes ranks 1 and 0. This recovers the exact exchange of one mod-25 factor for two mod-5 factors. The conic and isotropic effects are two different ways to change the same formula.
- Over extension fields a normalized additive profile need not be linear over the whole field. The inner induction here uses F_p and does not assert the formula in extension-field cases, nor an ordinal coloring.

## Replay

Adapted from Hardy's full-board elimination, extended with homogeneous profile relations. Checks the four fixed boards independently and 173 additional deterministic qualifying boards.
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

function predict(p,d,V) {
 const k=V.length,m=k*(p-1),e=d-1, R=[];
 let E=[V.map(()=>1)];
 for(let r=1;r<p;r++){
  E=E.flatMap(a=>Array.from({length:d},(_,j)=>a.map((x,i)=>x*V[i][j]%p)));
  const C=rref(E,p).C;
  if(r===p-1&&C.length)return null;
  for(const u of C)R.push({r,u});
  if(!C.length)break; // multiplication by nonvanishing linear forms persists pointwise
 }
 const c=R.length;
 const rho=c?rref(R.map(x=>R.map(y=>x.r+y.r===p-1?dot(x.u,y.u):0)),p).rank:0;
 return [m-k+1-2*c+rho,k-1+2*c-2*rho,...(e>2?[rho]:[]),...Array(Math.max(0,e-3)).fill(0)];
}
const five=Array.from({length:5},(_,t)=>[1,t,t*t%7]);
const a5=[[1,3,0],[1,1,1],[1,0,1],[1,1,0],[0,1,4],[1,2,0],[1,3,2]];
const b5=[[0,1,4],[1,4,1],[1,3,3],[1,3,0],[0,0,1],[1,4,4],[1,1,1]];
for(const [p,d,V,w] of [[7,3,[...five,[1,5,4]],"23,13"],[7,3,[...five,[1,1,0]],"25,11"],[5,3,a5,"13,14"],[5,3,b5,"12,16"]]){
 const C=predict(p,d,V), B=board(p,d,V);
 if(C?.join()!==w||B.join()!==w)throw Error([p,C,B,w]);
}
let seed=53137, num=0;
const rnd=n=>{seed=(Math.imul(seed,1664525)+1013904223)>>>0;return seed%n};
for(const [p,d,attempts] of [[3,3,45],[3,4,55],[5,3,75],[7,3,45]]){
 const A=Array.from({length:p**d-1},(_,i)=>Array.from({length:d},(_,j)=>Math.floor((i+1)/p**j)%p)).filter(v=>v.find(Boolean)===1);
 for(let i=0;i<attempts;i++){
  const A2=A.slice(),k=2+rnd(Math.min(9,A.length)-1);
  for(let j=0;j<k;j++){const b=j+rnd(A.length-j);[A2[j],A2[b]]=[A2[b],A2[j]]}
  const V=A2.slice(0,k), C=predict(p,d,V);if(!C)continue;
  const B=board(p,d,V);if(C.join()!==B.join())throw Error([p,d,V,C,B]);num++;
 }
}
console.log(num);
```
