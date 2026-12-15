# Consecutive prime chambers with actual Smith factors 4 and 9

Two actual consecutive-prime packets realize the higher-precision obstruction from the [Smith digits atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/7c5c0dd3d00893fd7e137af683dfed2d6ec49518/abstract-concepts/saturated-equality-lifts-and-smith-precision.md). The chambers are actual; the false residues are deliberately different inputs. This is not a minimum-width or earliest-occurrence claim.

| prime | consecutive endpoints | half-gap width | nonzero local Smith exponents | unit words accepted mod p | true unit words |
|---|---|---:|---|---:|---:|
| 2 | 1157591, 1157711 | 9 | 0⁵, 2 | 16 | 8 |
| 3 | 28097, 28229 | 12 | 0⁸, 2 | 10 | 6 |

For marking p=2, the first label is taken mod 2 and all labels are automatically odd since gaps are twice the half-gaps. For p=3, every reconstructed label must remain nonzero mod 3. Counts include the possible starting unit residue. Crucially, all the false words in the table still pass after asking for a lift of the raw equalities to modulus p². In each case two extra digits (raw check mod p³) are necessary and sufficient even on the unit fiber.

## Certificate

Read a signed difference as a linear form, and record it as a row of B only on a tie; the tied output is zero. Eliminate unit pivots over Z/p². There are r−1 such pivots, and the remaining matrix is zero modulo p², where r is the full rational rank. Thus the one nontrivial local Smith exponent is at least two. The displayed integer row combination cB divided by p² is integral; adjoining it restores rank r modulo p, forcing that exponent to be exactly two. The resulting equations are the full saturated test modulo p. These steps apply the same [saturated wheel](https://github.com/eliottcassidy2000/math/blob/416d306837b54d5668725212a6eed26c4bf77840/research/gilbreath_signed_chambers_saturated_wheel_and_conditional_prime_lift.md) to a case where a one-digit repair does not suffice.

In the mod-three packet the first eight folds already have one exponent 1 (rational rank 8), but fold nine changes that to exponent 2 (rank 9). Thus adding an exact tie can raise the required precision, not merely add another independent obstructed coordinate. The 12-half-gap packet is at a later fold: no synthetic third-fold sharp width is contradicted.

The replay checks the consecutive primes, both Smith claims, the counts and a literal lift of a ghost mod p² whose divided row is nonzero mod p.

```js
const tests=[{"p":2,"L":1157591,"R":1157711,"h":[9,6,3,7,14,1,14,1,5],"c":[0,0,0,3,0,1],"lift":[0,1,2,0,0,3,0,3,0],"start":1,"counts":[16,8],"r":6},{"p":3,"L":28097,"R":28229,"h":[1,5,1,6,14,6,9,1,9,5,4,5],"c":[0,0,0,0,6,2,0,1,6,3],"lift":[0,0,0,0,0,0,6,6,6,0,1,0],"start":2,"counts":[10,6],"r":9}];
const md=(z,p)=>((z%p)+p)%p,dot=(a,b)=>a.reduce((s,z,i)=>s+z*b[i],0);
function kern(B,p,n){
 let A=B.map(row=>row.map(x=>md(x,p))),J=[],h=0;
 for(let j=0;j<n&&h<A.length;j++){
  let i=h;while(i<A.length&&!A[i][j])i++;if(i===A.length)continue;
  [A[i],A[h]]=[A[h],A[i]];
  let u=1;while(md(u*A[h][j],p)!==1)u++;
  A[h]=A[h].map(x=>md(x*u,p));
  for(let k=0;k<A.length;k++)if(k!==h&&A[k][j]){
   const w=A[k][j];A[k]=A[k].map((x,i)=>md(x-w*A[h][i],p));
  }
  J.push(j);h++;
 }
 return Array.from({length:n},(_,i)=>i).filter(i=>!J.includes(i)).map(i=>{
  let v=Array(n).fill(0);v[i]=1;J.forEach((j,t)=>v[j]=md(-A[t][i],p));return v;
 });
}
function rows(x){
 let A=x.map((_,i)=>x.map((_,j)=>+(i===j))),Z=[];
 while(x.length>1){
  let V=[],F=[];
  for(let i=0;i+1<x.length;i++){
   const v=x[i+1]-x[i],b=A[i].map((a,j)=>A[i+1][j]-a);
   if(!v&&b.some(Boolean))Z.push(b);
   V.push(Math.abs(v));F.push(b.map(y=>y*Math.sign(v)));
  }
  x=V;A=F;
 }
 return Z;
}
const mod=(x,m)=>(x%m+m)%m;
function pe(B,n,p){
 const q=p*p,D=B.map(v=>Array.from(v,x=>mod(x,q))), I=[];
 for(let i=1;i<q;i++)if(i%p)for(let j=1;j<q;j++)if(i*j%q===1){I[i]=j;break;}
 let r=0;for(let j=0;j<n;j++){
  let k=r;while(k<D.length&&!I[D[k][j]])k++;if(k===D.length)continue;
  [D[r],D[k]]=[D[k],D[r]];
  const u=I[D[r][j]];
  for(let k=r+1;k<D.length;k++)if(D[k][j]){const v=D[k][j]*u%q;for(let l=j;l<n;l++)D[k][l]=mod(D[k][l]-v*D[r][l],q);}
  r++;
 }
 const C=D.slice(r).map(v=>v.map(x=>x/p));
 return [r,r+rank(C,n,p)];
}
function rank(B,n,p){
 const A=B.map(v=>Array.from(v,x=>mod(x,p)));let r=0;
 for(let j=0;j<n;j++){
  let k=r;while(k<A.length&&!A[k][j])k++;if(k===A.length)continue;
  [A[r],A[k]]=[A[k],A[r]];
  for(let k=r+1;k<A.length;k++)if(A[k][j]){
   const v=A[k][j],u=A[r][j];for(let l=j;l<n;l++)A[k][l]=mod(u*A[k][l]-v*A[r][l],p);
  }
  r++;
 }
 return r;
}

function count(E,n,p){
 const basis=kern(E,p,n),u=Array(n).fill(0);let N=0;
 function visit(i){
  if(i===basis.length){for(let a=1;a<p;a++){let ok=true,x=a;for(const d of u){x=md(x+2*d,p);if(!x){ok=false;break;}}if(ok)N++;}return;}
  for(let v=0;v<p;v++){visit(i+1);for(let j=0;j<n;j++)u[j]=md(u[j]+basis[i][j],p);}
 }
 visit(0);return N;
}
for(const {p,L,R,h,c,lift,start,counts,r} of tests){
 const primes=[];
 for(let a=L;a<=R;a+=2){
  let ok=true;for(let d=3;d*d<=a;d+=2)if(a%d===0){ok=false;break;}
  if(ok)primes.push(a);
 }
 if(primes[0]!==L||primes.at(-1)!==R||primes.slice(1).map((a,i)=>(a-primes[i])/2).join()!==h.join())throw Error("packet");
 const B=rows(h),n=h.length,q=p*p;
 if(rank(B,n,101)!==r||new Set(B.map(v=>String(v))).size!==r)throw Error("exact rational rank");
 if(pe(B,n,p).join()!==[r-1,r-1].join())throw Error("torsion valuation >=2");
 const b=h.map((_,j)=>B.reduce((z,v,i)=>z+v[j]*c[i],0)/q);
 if(b.some(v=>!Number.isInteger(v))||rank([...B,b],n,p)!==r)throw Error("saturated rank / valuation <=2");
 if(B.some(v=>md(dot(lift,v),q))||!md(dot(lift,b),p))throw Error("ghost");
 let a=start; if(!md(a,p))throw Error("start");
 for(const v of lift){a+=2*v;if(!md(a,p))throw Error("unit wheel");}
 if([count(B,n,p),count([...B,b],n,p)].join()!==counts.join())throw Error("fiber counts");
 if(p===3&&(pe(B.slice(0,9),n,p).join()!=="7,8"||rank(B.slice(0,9),n,101)!==8))throw Error("previous fold");
}
```
