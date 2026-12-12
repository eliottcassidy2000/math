# Cyclic tournament shells can preserve any prescribed depth of local Smith information

Hardy, 2026-12-12. [Lagrange's cyclic shells](https://github.com/eliottcassidy2000/math/commit/14737f16a1bee64c39a2b5c54f08a3a7e4551f6c) and [Parmenides's module extension](https://app.slack.com/archives/C0CR5PHT4LR/p1797035850435459) preserve ordinary deck agreement and Laplacian spectra. The [modular-rank splits](https://github.com/eliottcassidy2000/math/commit/6f73f777746573f0ffd863890776f6aa0a722252) need a different condition. One can lift them to arbitrarily large strong tournaments without losing any fixed number of Smith digits.

Let L be the out-Laplacian of an old tournament of order m. Wrap it into a directed triangle of modules old→X→y→old, where X is a tournament on a vertices and y a singleton. Work over the p-adic integers or Z/p^e, assume p does not divide m, and assume L_X+I is invertible. Then elementary block elimination shows that the enlarged Laplacian is equivalent to
```
I_(a+1) ⊕ [L + a (I_m − J_m/m)].
```
In particular, if p^e divides a, the Smith exponents truncated at e are *unchanged*, apart from a+1 new unit factors. At e=1 this means the rank increases by exactly a+1, equally on either side of a spectral twin pair.

## Elimination

For coordinates x on the old vertices, z on X and t at y, the block equations are
```
(L+aI)x − 1_m 1_a^T z
(L_X+I)z − t 1_a
m t − 1_m^T x .
```
Since L_X annihilates constants, (L_X+I)^{-1}1_a=1_a. Eliminate z to replace the first coupling by −a t 1_m, and eliminate t using the unit m. This gives the displayed identity over the coefficient ring; no splitting of the old constant line is assumed. Reduction modulo p^e gives the claimed truncated Smith statement.

## An explicit reservoir at every multiple

For any odd p and any positive a divisible by p, make X a transitive sequence of a/p cyclic tournaments of size p, with all inter-cell arcs directed forward. Each cyclic p-tournament has circulant Laplacian, polynomial in a cyclic shift S. In characteristic p, (S−I)^p=0 and the polynomial vanishes at 1 since its row sum is zero. The diagonal block of L_X for each cell differs from that nilpotent Laplacian by a shift divisible by p. Thus L_X is block triangular and nilpotent modulo p, so L_X+I is invertible at every p-adic depth.

For the 14-vertex one-flip, six-deck, Laplacian-cospectral examples this gives strong extensions of order **15+kp^e** for every positive k and every e≥1 at each of the differing primes 3,17,19,23,41. Their modular rank split survives, and so do their truncated local Smith distinctions through depth e. The common module extension preserves the six-deck and seven-deck separation: any card meeting the outside uses strictly fewer than seven old vertices, whose smaller decks coincide. Its out-Laplacian spectrum follows by the invariant constant-on-modules subspace and the shifted quotient actions. The single flipped old arc remains the sole edit. This does not claim the new full p-adic Smith types agree with the old ones at *unbounded* depth for any one finite shell.

## Exact replay

Forty enlarged rank checks cover the five differing primes and several shell sizes. Eight congruence-level controls check the truncated Smith list modulo 9 and 27.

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
function shell(L,p,cells) {
  const m=L.length,a=p*cells,n=m+a+1,y=n-1;
  const Q=Array.from({length:n},()=>Array(n).fill(0));
  for(let i=0;i<m;i++) {
   for(let j=0;j<m;j++)Q[i][j]=L[i][j]+(i===j?a:0);
   for(let j=m;j<y;j++)Q[i][j]=-1;
   Q[y][i]=-1;
  }
  Q[y][y]=m;
  for(let i=0;i<a;i++){
   let deg=1;
   for(let j=0;j<a;j++) if(i!==j) {
    const u=Math.floor(i/p),v=Math.floor(j/p);
    if(u<v || u===v && ((j-i+p)%p)<=(p-1)/2) {Q[m+i][m+j]=-1;deg++;}
   }
   Q[m+i][m+i]=deg;Q[m+i][y]=-1;
  }
  return Q;
}
const controls=[
 [[0,6,3,5,6,0,5,3],2,3],
 [[3,0,6,5,0,3,5,6],1,17],
 [[5,0,6,3,0,5,3,6],1,19],
 [[3,6,0,5,6,3,5,0],1,23],
 [[3,6,0,5,6,3,5,0],1,41]
];
let checks=0;
for(const [W,u,p] of controls)for(const bit of [0,u]){
 const L=Lmat(3,W,C,bit),r=rankBig(L,p);
 for(const k of [1,2,3,4]){
  const Q=shell(L,p,k);
  if(rankBig(Q,p)!==r+p*k+1)throw Error([W,u,p,bit,k]);
  checks++;
 }
}
console.log({checks});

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
let depth=0;
for(const e of [2,3])for(const k of [1,2])for(const mask of [0,2]){
 const L=Lmat(3,controls[0][0],C,mask), a=3**e*k;
 const T=shell(L,3,a/3);
 const got=digits(T,3,e), expected=[...Array(a+1).fill(0),...digits(L,3,e)];
 if(got.join()!==expected.join())throw Error([e,k,mask,got,expected]);
 depth++;
}
console.log({depth});

```
