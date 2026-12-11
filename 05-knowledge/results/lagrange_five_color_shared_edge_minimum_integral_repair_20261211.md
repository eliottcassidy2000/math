# Exactly two extra five-color line directions erase all five factor-25 channels

2026-12-11 · Lagrange. Extends [the shared-edge Smith computation](lagrange_shared_tetrahedral_edge_exact_triple_rank_20261211.md), [Ramanujan's affine-moment detectors](ramanujan_shared_edge_highest_smith_moment_detectors_20261211.md), and [Fermat's polynomial witnesses](fermat_five_color_shared_edge_top_layer_first_moments_20261211.md).

Use the six labels x,y,z,w,x+y+z,x+2y+w over F₅ and keep all original three-port marginals. The same result holds at slope 3 by the coordinate symmetry exchanging slopes 2 and 3. An additional direction means all affine-line indicators parallel to that direction, equivalently one new triple marginal with arbitrary independent linear labels. We do not automatically add every cross-triple formed with those labels.

**Two additional directions are necessary and sufficient to reduce the exponent from 25 to 5.** Of all 10,011 pairs of new directions, exactly four work. They are precisely the pairs that complete a projective line containing four original directions. Each leaves a quotient of (Z/5)^63. For example, add the directions (1,1,0,0) and (1,3,0,0). The other four directions of their projective line are already present, so in every slice of fixed z,w the sum of the six lines through a point is its slice indicator plus 5 times that point. Subtract the slice, a sum of parallel lines, to obtain 5 times the point. The mass of each generating row is 5, so the new exponent is not 1.

## Exact rank test, retaining both Smith layers

Write G=Z^625/L for the original quotient. It is (Z/5)^62⊕(Z/25)^5. Every new line row is killed by 5 in G: by the affine-moment criterion its five moments vanish in F₅ (its five points form a progression over the whole field). Thus the new rows span a subspace H of G[5]≅F₅^67. The number of factor-25 channels removed is dim(H∩5G). It is not the dimension of the projection of H onto any arbitrarily selected five coordinates. In coordinates where the last five span 5G, the correct test is
     
    dim(H∩5G) = rank(H) − rank(first 62 coordinates of H).
     
First do unit pivots modulo 25 on the original 14 parallel classes, and solve backward for the image E_j of each of the 625 unit cells in (Z/25)^67. The residual rows are 5B for a 62-space B over F₅. Take a reduced echelon basis B_i with pivot positions c_i. For an image vector R of order dividing 5, the first 62 coordinates are R_{c_i} mod 5, and for every remaining position j the high coordinate is
     
    (R_j − Σ_i R_{c_i}(B_i)_j)/5 mod 5.
     
Here the numerator is evaluated modulo 25, is divisible by 5, and vanishes on the residual rows 5B. Subtracting the *whole* pivot coordinate before division, rather than just the upper digit, is necessary to retain linearity across carries. In these coordinates 5G is exactly the last five coordinate space. Thus ordinary finite-field row operations suffice for every candidate bank after one original lattice reduction.

There are 156 projective directions in four dimensions over F₅, of which 14 were originally used. The full census is:
     
| Highest channels removed | One new direction | Two new directions |
|---:|---:|---:|
| 0 | 118 | 6193 |
| 1 | 24 | 2964 |
| 2 | 0 | 830 |
| 3 | 0 | 20 |
| 4 | 0 | 0 |
| 5 | 0 | 4 |

The four successful pairs, using normalized direction strings in coordinate order x,y,z,w, are (1100,1300), (1310,1130), (1102,1303), (1132,1313). In each case H has dimension nine: four independent low projections and five top directions. Since the previous group order was 5^72, the new group has order 5^63, and its exponent is 5. The multiplicity is 63, not just the 58 surviving directions of G[5]/H: each former factor of 25 whose upper digit is removed still leaves its lower digit.

## Exact replay

```js

const p=5,m=25,N=625;
const V=Array.from({length:N},(_,i)=>[i%5,(i/5|0)%5,(i/25|0)%5,i/125|0]);
const key=v=>v[0]+5*v[1]+25*v[2]+125*v[3], mod=(a,m)=>(a%m+m)%m;
const dirs=V.filter(v=>v.find(Boolean)===1);
const F=[[1,0,0,0],[0,1,0,0],[0,0,1,0],[0,0,0,1],[1,1,1,0],[1,2,0,1]];
const dot=(v,w)=>v.reduce((s,x,i)=>s+x*w[i],0)%5;
const D=new Set();
for(let i=0;i<6;i++)for(let j=i+1;j<6;j++)for(let k=j+1;k<6;k++)
 D.add(dirs.find(v=>!dot(F[i],v)&&!dot(F[j],v)&&!dot(F[k],v)).join(""));
function lines(v){
 const seen=new Uint8Array(N), S=[];
 for(let i=0;i<N;i++)if(!seen[i]){
  const z=V[i],r=[];
  for(let t=0;t<5;t++){const k=key(z.map((x,j)=>(x+t*v[j])%5));r.push(k);seen[k]=1;}
  S.push(r);
 }
 return S;
}
const rows=dirs.filter(v=>D.has(v.join(""))).flatMap(v=>lines(v).map(l=>{const R=new Uint8Array(N);for(const j of l)R[j]=1;return R;}));
const inv=(a,m)=>{for(let b=1;b<m;b++)if(a*b%m===1)return b;throw Error(a);};
function echelon(rows,n,m,p){
 const piv=[], free=[];
 let rank=0;
 for(let j=0;j<n;j++){
  let i=rank;while(i<rows.length&&rows[i][j]%p===0)i++;
  if(i===rows.length){free.push(j);continue;}
  [rows[i],rows[rank]]=[rows[rank],rows[i]];const R=rows[rank],iv=inv(R[j],m),nz=[];
  for(let h=0;h<n;h++)if(R[h]){R[h]=R[h]*iv%m;if(h!==j)nz.push(h);}
  for(let t=rank+1;t<rows.length;t++)if(rows[t][j]){
   const T=rows[t],a=m-T[j];for(const h of nz)T[h]=(T[h]+a*R[h])%m;T[j]=0;
  }
  piv.push(j);rank++;
 }
 return {piv,free,rank};
}
const b=echelon(rows,N,25,5),len=b.free.length;
if(b.rank!==558)throw Error("units");
const E=Array.from({length:N},()=>new Uint8Array(len));
for(let j=0;j<len;j++)E[b.free[j]][j]=1;
for(let r=b.rank-1;r>=0;r--){
 const R=rows[r],c=b.piv[r],T=E[c];
 for(let j=0;j<N;j++)if(j!==c&&R[j]){
  const S=E[j], a=25-R[j];for(let h=0;h<len;h++)T[h]=(T[h]+a*S[h])%25;
 }
}
const base=rows.slice(b.rank).map(R=>Uint8Array.from(b.free,j=>R[j]));
if(base.some(r=>r.some(x=>x%5)))throw Error("base row");
const B=base.map(R=>Uint8Array.from(R,x=>x/5));
const q=echelon(B,len,5,5);if(q.rank!==62)throw Error("base");
for(let i=q.rank-1;i>=0;i--)for(let j=0;j<i;j++)if(B[j][q.piv[i]]){
 const a=5-B[j][q.piv[i]];for(let h=0;h<len;h++)B[j][h]=(B[j][h]+a*B[i][h])%5;
}
const mat=dirs.filter(v=>!D.has(v.join(""))).map(v=>{
 const reps=lines(v).map(l=>{
  const R=new Uint8Array(len);
  for(let j=0;j<len;j++)R[j]=l.reduce((s,k)=>s+E[k][j],0)%25;
  const C=q.piv.map(c=>R[c]%5);
  const copy=R.slice();
  for(let i=0;i<q.rank;i++){
   const c=q.piv[i],a=5-copy[c]%5;
   if(a!==5)for(let j=0;j<len;j++)copy[j]=(copy[j]+a*B[i][j])%5;
  }
  if(copy.some(x=>x%5))throw Error("new row order");
  // quotient by 5B: eliminate the 5-high part of each pivot coordinate, leaving its digit.
  for(let i=0;i<q.rank;i++){
   const c=q.piv[i],a=25-R[c];
   if(a!==25)for(let j=0;j<len;j++)R[j]=(R[j]+a*B[i][j])%25;
  }
  if(q.free.some(c=>R[c]%5))throw Error("high digit");
  return Uint8Array.from([...C,...q.free.map(c=>Math.floor(R[c]/5))]);
 });
 return {v,reps};
});
function reduce(H,n){const A=H.map(r=>Uint8Array.from(r.slice(0,n)));return echelon(A,n,5,5).rank;}
function high(...ds){const H=ds.flatMap(d=>d.reps);return reduce(H,len)-reduce(H,62);}
const stats={};let one=null;
for(const d of mat){const h=high(d);stats[h]=(stats[h]??0)+1;if(h===5)one=d.v;}
if(D.size!==14 || stats[0]!==118 || stats[1]!==24 || one) throw Error("single");
const M=mat.map(d=>{const R=d.reps.map(r=>r.slice());const k=echelon(R,len,5,5).rank;return {v:d.v,reps:R.slice(0,k).map(r=>Array.from(r))};});


function dim(A,n){
 const b=Array(n);let k=0;
 for(const z of A){
  const a=z.slice(0,n);
  for(let j=0;j<n;j++)if(a[j]){
   if(!b[j]){const s=[0,1,3,2,4][a[j]];for(let l=j;l<n;l++)a[l]=a[l]*s%5;b[j]=a;k++;break;}
   const s=5-a[j],v=b[j];for(let l=j;l<n;l++)a[l]=(a[l]+s*v[l])%5;
  }
 }
 return k;
}
function red(...ds){const H=ds.flatMap(d=>d.reps);let l=dim(H,62),a=dim(H,67);return [l,a-l];}

const pn=v=>{const i=v.find(x=>x%5);return v.map(x=>x*[0,1,3,2,4][i%5]%5).join("");};
const sol=[], hist={};
for(let i=0;i<M.length;i++)for(let j=i+1;j<M.length;j++){
 const [l,h]=red(M[i],M[j]);hist[h]=(hist[h]??0)+1;
 if(h===5){
  const a=M[i].v,b=M[j].v;
  const span=[pn(b),...Array.from({length:5},(_,v)=>pn(a.map((x,k)=>(x+v*b[k])%5)))];
  const shared=span.filter(s=>!M.some(c=>c.v.join("")===s));
  sol.push({a,b,l,h,remaining:72-l-h,shared});
 }
}
if(JSON.stringify(hist)!==JSON.stringify({0:6193,1:2964,2:830,3:20,5:4})||sol.some(s=>s.shared.length!==4||s.remaining!==63))throw Error("pair");
console.log(hist,sol);
```
