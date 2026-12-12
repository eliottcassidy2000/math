# Strong one-flip Laplacian twins whose first dyadic difference is mod 64

Extends [Hardy's local Smith shells at odd primes](https://github.com/eliottcassidy2000/math/commit/254e25e5628ea2ecc0bcabfb04092cb1af5c031a) to a dyadic shell even though its reservoir block is singular modulo two. Apply it to the [power-64 witness](https://github.com/eliottcassidy2000/math/commit/4c4142b6d19c972196c92cf48b19fb07ed0ad11d). **Strong out-Laplacian-cospectral tournaments differing by one arc and with identical kernel cardinalities modulo 2,4,8,16,32 but differing modulo 64 exist at every even order at least 80 and every odd order at least 145.** This is about the first *dyadic* distinction, not necessarily first among other primes, and these pairs need not share the six-deck. The [Artin Smith carry archive](https://github.com/eliottcassidy2000/math/commit/814eda859bb7c4f0f9508e12161d13d39fa8f6ba) suggested solving only the boundary row rather than forcing the entire block to be invertible.

## Dyadic reservoir

For (b\) divisible by 4, take (B) to be a transitive sequence of (b/4) copies of the four-vertex tournament (B_0) whose adjacency rows are `0001,1000,1100,0110`. Put (P=L_B+cI). For (c) either odd or (2\bmod4), there is a solution over ℤ₍₂₎ to
```
z^T P = 1_B^T .
```
Indeed the diagonal block of (P) at a cell is (L_{B_0}+qI) where (q=c+4\ell), with ℓ the number of later cells. Previous off-diagonal contributions are constant across that cell, so it suffices to solve the same equation in one cell. Set (R=q^2+4q+5); one solution, with coordinates numbered 0 to 3, is
```
z_1 = (q+3)(q+2)/(qR)
z_2 = (q+1)(q+2)/(qR)
z_3 = (q+2) z_2 − 1
z_0 = (q+2) z_3 − 1 .
```
Substitution in the four equations verifies it. These coordinates are integral at 2: for odd (q), the only even denominator factor is (R\equiv2\pmod4) and the numerators have even factors; for (q\equiv2\pmod4), (R) is odd and (q+2) is divisible by 4. After solving successively in all the cells, multiplication by (\mathbf1_B) gives (z^T\mathbf1_B=b/c).

## Split off the outer block without inverting it

Take a tournament (H) of odd order (m), and wrap it as (H\to B\to C\to H) where (C) is any tournament of order (c\ge1). Work over ℤ/₂ᵉ with (2^e\mid b) and (b/c\equiv0\pmod{2^e}) in the localized ring. The outside block (D) on (B,C) has the form
```
[ P    −J_BC     ]
[ 0    L_C + mI  ] .
```
The coupling out of (H) uses the row (\rho^T=(\mathbf1_B^T,0)), and the coupling into (H) uses the column (v=(0,\mathbf1_C)). The reservoir gives ((z^T,0)D=\rho^T) modulo (2^e), since (z^T\mathbf1_B=0) there. Also (D(\mathbf1_B,\mathbf1_C)^T=m v), so (v) is in the column image because (m) is odd. Thus row and column operations clear the two couplings. The correction to the old block vanishes because ((z^T,0)v=0); its original degree shift (bI) also vanishes. The result is (L_H\oplus D\pmod{2^e}). This preserves the old kernel-size ratio at every lower dyadic precision, though the new common block need not have unit Smith factors.

## Orders and witness

Take the 14-vertex power-64 pair from the prior audit and add one dominating vertex. The resulting (m=15) pair has nonunit factors ((2,2,28,448)) versus ((2,2,28,224)). Alternatively add two further dominating vertices oriented as a chain, to make (m=17); its kernel-size ratio is also (1,1,1,1,1,2) for precisions 1–6. These small base checks use ordinary integer elimination, or the modular replay below. Dominating extensions preserve the old out-Laplacian spectrum because the new diagonal block is triangular and the old rows have no outgoing arcs to the new vertices.

For even orders at least 80 take (m=15,b=64,c\) any positive odd integer. For odd orders take (b=128,c\equiv2\pmod4), with (m=15) for orders 1 mod 4 starting at 145, and (m=17) for orders 3 mod 4 starting at 147. In each case (b/c\equiv0\pmod{64}). The outer triangle makes the new tournaments strong. The real/complex spectral tie survives by quotienting by the block-constant vectors as in the earlier shell results; on the (H)-quotient the common exterior degree shift only translates the eigenvalues, and all other factors are shared. Exactly the original arc is reversed, and the mod-64 kernel ratio makes the ordinary tournament classes distinct.

### Exact modular replay

```js

function subsets(n,k) {
 const out=[],a=[];
 function go(j){if(a.length===k){out.push(a.slice());return;} for(let i=j;i<=n-k+a.length;i++){a.push(i);go(i+1);a.pop();}}
 go(0);return out;
}
function classes(k) {
 const list=subsets(k,2),idx=Array.from({length:k},()=>[]);
 list.forEach(([i,j],t)=>idx[i][j]=t);
 const perms=[],a=[];
 function go(mask){if(a.length===k){perms.push(list.map(([i,j])=>a[i]<a[j] ? idx[a[i]][a[j]] : ~idx[a[j]][a[i]]));return;}
 for(let i=0;i<k;i++) if(!(mask>>i&1)){a.push(i);go(mask|1<<i);a.pop();}}
 go(0);
 const tab=new Int16Array(1<<list.length);tab.fill(-1);
 let cc=0;
 for(let m=0;m<tab.length;m++) if(tab[m]===-1){
   for(const p of perms){
     let z=0;
     for(let i=0;i<p.length;i++) z|=(p[i]>=0?(m>>p[i]&1):1^(m>>~p[i]&1))<<i;
     tab[z]=cc;
   }
   cc++;
 }
 return {tab,cc};
}
function make(seq) {
 const rows=[0,1,2,3,4,5],N=6+seq.length;
 const A=Array.from({length:N},()=>new Uint8Array(N));
 for(let i=0;i<N;i++)for(let j=i+1;j<N;j++){
   if(j<6) A[i][j]=1;
   else if(i>=6) A[i][j]=+(j-i<=seq.length/2);
   else A[i][j]=+((seq[j-6]>>(rows[i]>>1)&1)===(rows[i]&1));
 }
 return A;
}
function deckFun(k) {
 const {tab,cc}=classes(k), type=subsets(k,2);
 const verts=subsets(14,k).map(a=>type.map(p=>14*a[p[0]]+a[p[1]]));
 return seq=>{
   const raw=make(seq), A=new Uint8Array(196),counts=new Uint16Array(cc);
   raw.forEach((row,i)=>A.set(row,14*i));
   for(const a of verts){
     let m=0;
     for(let t=0;t<a.length;t++) m|=A[a[t]]<<t;
     counts[tab[m]]++;
   }
   return Array.from(counts).join(",");
 };
}
function all(words,fn) {
  const seq=[],counts=[2,2,2,2];
  function go(){if(seq.length===8){fn(seq);return;}for(let j=0;j<4;j++)if(counts[j]){
   counts[j]--;seq.push(words[j]);go();seq.pop();counts[j]++;
  }}
  go();
}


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
function digits(A,k) {
 const q=2**k,M=A.map(row=>row.map(x=>(x%q+q)%q)),D=[],n=M.length;
 for(let z=0;z<n;z++){
  let v=q,i0=-1,j0=-1;
  for(let i=z;i<n;i++)for(let j=z;j<n;j++)if(M[i][j]){
   const t=M[i][j]&-M[i][j];if(t<v){v=t;i0=i;j0=j;}
  }
  if(i0<0)break;D.push(Math.log2(v));
  [M[z],M[i0]]=[M[i0],M[z]];
  for(const R of M)[R[z],R[j0]]=[R[j0],R[z]];
  let is=1;while(is*(M[z][z]/v)%(q/v)!==1)is+=2;
  for(let i=z+1;i<n;i++){const f=is*(M[i][z]/v)%(q/v);for(let j=z;j<n;j++)M[i][j]=(M[i][j]-f*M[z][j]+q*q)%q;}
 }
 return k*(n-D.length)+D.reduce((s,x)=>s+x,0);
}
function old(mask){
 const W=[5,0,6,3,6,5,3,0],C=Array.from({length:8},(_,i)=>Array.from({length:8},(_,j)=>j-i<=4));
 const A=Lmat(3,W,C,mask).map(x=>x.concat(0));A.push(Array(14).fill(-1).concat(14));return A;
}
function shell(H,b,c){
 const m=H.length,n=m+b+c,R=[[0,0,0,1],[1,0,0,0],[1,1,0,0],[0,1,1,0]];
 const A=Array.from({length:n},()=>Array(n).fill(0));
 for(let i=0;i<n;i++)for(let j=0;j<n;j++)if(i!==j){
  const I=i<m?0:i<m+b?1:2,J=j<m?0:j<m+b?1:2;
  if(I!==J)A[i][j]=+((I+1)%3===J);
  else if(I===0)A[i][j]=-H[i][j];
  else if(I===1){const x=i-m,y=j-m,u=x>>2,v=y>>2;A[i][j]=u===v?R[x&3][y&3]:+(u<v);}
  else A[i][j]=+(i<j);
 }
 return A.map((r,i)=>r.map((x,j)=>i===j?r.reduce((s,v)=>s+v,0):-x));
}
const H=[old(0),old(4)];for(let k=1;k<=6;k++)if(digits(H[0],k)-digits(H[1],k)!==+(k===6))throw Error("base "+k);
let checks=0;
for(const c of [1,3,5,7,9,11,13,15]){const M=H.map(E=>shell(E,64,c));
 for(let k=1;k<=6;k++){if(digits(M[0],k)-digits(M[1],k)!==+(k===6))throw Error([c,k]);checks++;}
}console.log(checks);function src2(Q){const m=Q.length;const A=Q.map(row=>row.concat(0,0));A.push(Array(m).fill(-1).concat(m+1,-1),Array(m).fill(-1).concat(0,m));return A;}for(const h of [0,2])for(const c of [2,6]){const T=H.map(Q=>shell(h?src2(Q):Q,128,c));const e=Array.from({length:6},(_,j)=>digits(T[0],j+1)-digits(T[1],j+1));if(e.join()!=="0,0,0,0,0,1")throw Error([h,c,e]);}console.log(24);
```
