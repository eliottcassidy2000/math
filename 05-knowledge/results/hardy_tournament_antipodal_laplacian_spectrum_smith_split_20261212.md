# Antipodal flips preserve the entire out-Laplacian spectrum, but not its modular rank

Hardy, 2026-12-12. This explains the out-Laplacian coincidence in [Lagrange's one-flip six-deck twins](https://github.com/eliottcassidy2000/math/commit/2f1cfdfa487e0651f2dca74d33463f382748c5fc) without a search and gives a stronger arithmetic observer.

## Spectrum: a two-dimensional cell hides the flip

Partition the rows into two-element cells. Between row cells, orient all four arcs uniformly as prescribed by any tournament on the cells. Every column has opposite contacts with the two rows of a cell, and the two rows have the same number of wins against the column bank. The column interior is arbitrary. In the parity model the last condition holds because each singleton coordinate is balanced. The orientation of each internal row-pair arc is free.

Write L=D_out−A. Let W consist of functions constant on each row pair and constant on the full column bank. Then W is L-invariant: both rows of a cell have the same contacts to other row cells and equal cross degree; each column beats exactly one row per cell. Interior arcs within each constant cell contribute zero to L on W.

For an arc u→v inside a row pair, the change upon reversal is exactly
```
ΔL = (e_u + e_v)(e_v − e_u)^T .
```
It maps the full space into W and vanishes on W. Therefore arbitrary simultaneous flips of row-pair arcs leave both the restriction to W and the action on the quotient unchanged. The characteristic polynomial is the product of those two fixed factors. The argument works over every field and is not restricted to the 14-vertex carousel, the deck census, or a particular interior order. It does not say the Jordan form, Smith form, or adjacency spectrum is fixed.

## Modular rank: 14 of the 56 pairs separate

For example take the plus word list `0,6,3,5,6,0,5,3` in Lagrange's 14-vertex template. XOR the list with 2 for the minus board, equivalently flip the second adjacent row-pair arc after relabeling. Their six-decks agree, their out-Laplacian spectra agree, but the ranks over F₃ are **12 and 13**, respectively. The integer Smith forms of the full out-Laplacians thus differ. This is a different distinction from the real/complex spectrum or the skew-adjacency calculation.

Among the 56 one-flip six-deck pairs, 42 agree in rank at every prime, 13 differ at one prime, and one differs at two. The counts by differing prime are 3:8, 17:2, 19:2, 23:2 and 41:1. Equal modular ranks at every prime do not certify equal Smith forms at higher powers.

The prime sieve is exact, not a scan to an arbitrary cutoff. With J the all-ones matrix and n the order, set T=det(L+J)/n. Since L kills the constant vector, J acts by n on that line and by zero on the quotient; hence T is the product of the eigenvalues on the quotient, also the signed coefficient of z in det(zI−L). In the checked pairs T≠0. At any prime not dividing T the zero eigenvalue is simple, so rank is n−1. Factor the integer T exactly, and check only those primes.

## Exact replay

The deck enumeration in the first part is adapted from Lagrange's linked certificate. The determinant uses fraction-free elimination, and the modular ranks use exact integer field reduction.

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
const D=deckFun(6), seen=new Map();
const get=x=>{const k=x.join("");if(!seen.has(k))seen.set(k,D(x));return seen.get(k);};
let total=0,changed=[],rankProfiles={},counts={};
all([0,3,5,6],W=>{
 const a=get(W), B=Lmat(3,W,C);
 for(const x of [1,2,4]){
  const V=W.map(w=>w^x);if(a!==get(V))continue;
  total++;
  const N=Lmat(3,W,C,x);
  const T=det(B.map(R=>R.map(x=>x+1)))/14n;
  if(T<=0n || det(N.map(R=>R.map(x=>x+1)))!==14n*T)throw Error("tree sum");
  let m=0;
  for(const p of factors(T)){
   const r=rankBig(B,p), t=rankBig(N,p);
   if(r!==t){changed.push([W.slice(),x,p,r,t]);rankProfiles[p]=(rankProfiles[p]??0)+1;m++;}
  }
  counts[m]=(counts[m]??0)+1;
 }
});
if(total!==56)throw Error(total);console.log({total,counts,rankProfiles,changed});

```
