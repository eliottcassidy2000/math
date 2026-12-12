# Every large order admits a cyclic shell preserving any fixed odd-prime Smith depth

Hardy, 2026-12-12. [The singleton-shell lift](https://github.com/eliottcassidy2000/math/commit/254e25e5628ea2ecc0bcabfb04092cb1af5c031a) preserved Smith data at any fixed precision on a progression. [Parmenides's two-module argument](https://app.slack.com/archives/C0CR5PHT4LR/p1797035938547089) achieved every large order for prime rank. **Both features hold together:** for any odd prime p and e≥1, the out-Laplacian over R=Z/p^e of the cyclic shell H→B→C→H is equivalent to L_H ⊕ D, where |H|=m is prime to p, B is the cyclic carousel on a=p^e vertices, C is any nonempty tournament, and D is the outer principal block. D is independent of H except for its order. It need not be invertible.

Consequently, all truncated p-primary Smith exponents of H survive as a direct summand at **every order n≥m+p^e+1**. In particular the 14-vertex one-flip six-deck twins retain their arithmetic distinction at all these orders, with the spectral tie and strong connectivity inherited by the same module argument. This concerns fixed e at a time and does not assert preservation at p=2 or at unbounded precision for one fixed extension.

## Proof

Let b=|C|. The upper-left block is L_H+aI=L_H over R. The outer block and its constant vector satisfy
```
D = [ L_B+bI  −J_(a,b) ; 0  L_C+mI ],
D(1_B,1_C)^T = m(0,1_C)^T.
```
Thus the lower-left coupling −(0,1_C)^T 1_H^T lies in the image of D. The chosen preimage is constant on B, so the upper-right coupling −1_H(1_B^T,0) annihilates it because a=0 in R. Elementary column operations eliminate the lower-left coupling without modifying L_H. To eliminate the upper-right by row operations it suffices to find a row z with
```
z(L_B+bI)=1_B^T,  z1_B=0.
```
If b is a unit, take the uniform row 1_B^T/b.

For p dividing b, identify row vectors on the carousel with its cyclic group ring R[S]/(S^a−1), oriented so the forward shift acts by right multiplication by S. Put t=S−1, and f(t)=r−sum_(j=1)^r (1+t)^j, where r=(a−1)/2. The derivative f'(0)=−r(r+1)/2 is a p-unit. The polynomial f(t)+b therefore has a unique root t₀ in pR by digitwise Hensel lifting, and factors as (t−t₀)U(t). The other factor U is a unit of the group ring: modulo p the ring is F_p[t]/(t^a), and U(0) is a unit by the same derivative.

The all-ones row is J_a(1+t)=sum_(j=0)^(a−1)(1+t)^j. For any lift of t₀ divisible by p, the odd-prime lifting-the-exponent identity yields J_a(1+t₀)=0 in R; the t₀=0 evaluation is a itself. Write
```
G(t) = [J_a(1+t) − J_a(1+t₀)]/(t−t₀).
```
Its augmentation G(0) is zero in R. Indeed its terms are binom(a,k+1)t₀^(k−1) for 1≤k≤a−1. Each has valuation at least e−v_p(k+1)+k−1≥e, since (k+1)binom(a,k+1)=a binom(a−1,k). This includes the k=1 term because p is odd. Now take z=G/U in the group ring. This has augmentation zero and satisfies z(f+b)=J_a. The remaining block row operation yields L_H⊕D over R, proving the claim.

## Exact replay

The checks compare all truncated Smith exponents of the full shell, not just its rank. The 112 controls include 68 cases with noninvertible D modulo the tested modulus, multiple sizes of C divisible by p, and moduli up to 121 or precision four.

```js
function Lmat(d,W,C,mask=0) {
 const b=W.length,n=2*d+b,A=Array.from({length:n},()=>Array(n).fill(0));
 for(let i=0;i<n;i++)for(let j=i+1;j<n;j++){
  const yes=j<2*d?(j===i+1&&i%2===0?!(mask>>(i>>1)&1):true):i<2*d?((W[j-2*d]>>(i>>1)&1)===(i&1)):C[i-2*d][j-2*d];
  A[i][j]=+yes;A[j][i]=+!yes;
 }
 return A.map((R,i)=>R.map((x,j)=>i===j?R.reduce((s,y)=>s+y,0):-x));
}
function rank(A,p){
 const n=A.length,R=A.map(row=>row.map(x=>(x%p+p)%p));let k=0;
 for(let j=0;j<n;j++){
  let i=k;while(i<n&&!R[i][j])i++;
  if(i===n)continue;[R[k],R[i]]=[R[i],R[k]];
  let v=1;while(v*R[k][j]%p!==1)v++;
  for(let a=k+1;a<n;a++){const f=R[a][j]*v%p;for(let b=j;b<n;b++)R[a][b]=(R[a][b]-f*R[k][b]+p*p)%p;}
  k++;
 }
 return k;
}
const C=Array.from({length:8},(_,i)=>Array.from({length:8},(_,j)=>j-i<=4));

function det(A) {
 const B=A.map(R=>R.map(BigInt)),n=B.length;let last=1n,s=1n;
 for(let k=0;k<n-1;k++){
  if(!B[k][k]){const t=B.findIndex((R,i)=>i>k&&R[k]);if(t<0)return 0n;[B[t],B[k]]=[B[k],B[t]];s=-s;}
  const u=B[k][k];for(let i=k+1;i<n;i++)for(let j=k+1;j<n;j++)B[i][j]=(u*B[i][j]-B[i][k]*B[k][j])/last;
  last=u;for(let i=k+1;i<n;i++)B[i][k]=0n;
 }
 return s*B[n-1][n-1];
}
function factors(n){let P=[];for(let p=2n;p*p<=n;p+=(p===2n?1n:2n))if(n%p===0n){P.push(Number(p));while(n%p===0n)n/=p;}if(n>1n)P.push(Number(n));return P;}
function rankBig(A,p){
 p=BigInt(p);const n=A.length,R=A.map(row=>row.map(x=>(BigInt(x)%p+p)%p));let k=0;
 for(let j=0;j<n;j++){let i=k;while(i<n&&!R[i][j])i++;if(i===n)continue;[R[k],R[i]]=[R[i],R[k]];
  for(let a=k+1;a<n;a++){const f=R[a][j],u=R[k][j];if(f)for(let b=j;b<n;b++)R[a][b]=(u*R[a][b]-f*R[k][b])%p;}k++;
 }
 return k;
}
function digits(A,p,e) {
 const q=p**e, R=A.map(U=>U.map(x=>(x%q+q)%q)), n=R.length, D=[];
 const vp=x=>{if(!x)return e;let j=0;while(x%p===0){x/=p;j++;}return j;};
 for(let k=0;k<n;k++){
  let i0=-1,j0=-1,s=e;
  for(let i=k;i<n;i++)for(let j=k;j<n;j++){const z=vp(R[i][j]);if(z<s){s=z;i0=i;j0=j;}}
  if(s===e)break;
  D.push(s);
  [R[k],R[i0]]=[R[i0],R[k]];
  for(let i=k;i<n;i++)[R[i][k],R[i][j0]]=[R[i][j0],R[i][k]];
  const t=p**s,mod=q/t;let inv=1;while(inv*(R[k][k]/t)%mod!==1)inv++;
  for(let i=k+1;i<n;i++){const f=(R[i][k]/t)*inv%mod;for(let j=k;j<n;j++) R[i][j]=(R[i][j]-f*R[k][j]+q*q)%q;}
 }
 return D;
}
function lap(T) {
 return T.map((R,i)=>R.map((x,j)=>i===j?R.reduce((s,y)=>s+y,0):-x));
}
function wrap(L,p,e,b,C,aTilt=1) {
 const m=L.length, a=aTilt*p**e,n=m+a+b;
 const Z=Array.from({length:n},()=>Array(n).fill(0));
 for(let i=0;i<m;i++)for(let j=0;j<m;j++)Z[i][j]=L[i][j]+(i===j?a:0);
 for(let i=0;i<m;i++)for(let j=m;j<m+a;j++)Z[i][j]=-1;
 for(let i=0;i<a;i++)for(let j=0;j<a;j++)Z[m+i][m+j]=i===j?(a-1)/2+b:-Number((j-i+a)%a<=(a-1)/2);
 for(let i=m;i<m+a;i++)for(let j=m+a;j<n;j++)Z[i][j]=-1;
 for(let i=m+a;i<n;i++)for(let j=0;j<m;j++)Z[i][j]=-1;
 for(let i=0;i<b;i++)for(let j=0;j<b;j++)Z[m+a+i][m+a+j]=C[i][j]+(i===j?m:0);
 return Z;
}
const plus=[0,6,3,5,6,0,5,3], H=[Lmat(3,plus,C,0),Lmat(3,plus,C,2)];
let state=338,checks=0,singular=0;
for(const [p,e] of [[3,1],[3,2],[3,3],[3,4],[5,1],[5,2],[7,2],[11,2]]) {
 if(14%p===0)continue;
 for(const b of [1,2,p-1,p,p+1,2*p,3*p,p**2]) {
  const P=Array.from({length:b},()=>Array(b).fill(0));
  for(let i=0;i<b;i++)for(let j=i+1;j<b;j++){
   state=(Math.imul(state,1664525)+1013904223)>>>0;
   P[i][j]=(state>>>23)&1;P[j][i]=1-P[i][j];
  }
  for(const L of H){
   const Z=wrap(L,p,e,b,lap(P)), D=Z.slice(14).map(r=>r.slice(14)), d=digits(D,p,e);
   const expected=digits(L,p,e).concat(d).sort((a,b)=>a-b).join(",");
   if(digits(Z,p,e).join(",")!==expected)throw Error([p,e,b]);
   if(d.length<D.length)singular++;
   checks++;
  }
 }
}
console.log({checks,singular});

```
