# The 230,300 four-star banks: one charge repairs every integer digit in the best class

In the Hoffman–Singleton graph let L be the saturated integer lattice of −3 eigenvectors. An edge reading at uv is x(u)+x(v), and a star reads all seven edges at its center. [Euler's four-star pinning and integral defect](https://app.slack.com/archives/C0CR5PHT4LR/p1797068972102879) used four consecutive pentagon vertices and found last Smith factor 10. A complete census gives:

| Rank or nonunit factor of the edge-read map on L | Four-center sets |
|--|--:|
| rank 21, last Smith factor 2 | 97,125 |
| rank 21, last Smith factor 4 | 42,000 |
| rank 21, last Smith factor 10 | 6,300 |
| rank 20 | 64,750 |
| rank 19 | 20,125 |

In every full-rank row the first twenty factors are 1. In particular **centers 0,1,2,5 lose only one binary digit, and reading any single vertex value recovers it**. The same holds for every bank in the factor-2 class. This repair works across every prime, not just rationally.

The binary loss is fundamental for edge readings: the vector that is +1 on the pentagon chart and −1 on the pentagram chart lies in L because every vertex has two neighbors in its chart and five across. Its reduction is the nonzero all-ones vector, invisible to every edge sum, regardless of the number of stars. At a bank with factor 2 the mod-2 kernel is exactly its span. Any single vertex charge detects it; at odd primes the edge bank already has full rank. Thus adjoining that charge makes the read map primitive. No collection of edge sums alone can do so.

## Exact census and precision

Use the two 5×5 charts with cross rule l=j+ik; the code below numbers the pentagon chart first. Each certified physical automorphism permutes reading rows and acts unimodularly on L. Exploring center sets under the [five physical permutations in Heraclitus's certificate](https://github.com/eliottcassidy2000/math/commit/bd049c8038349304d01b8e114a40b352ee1e1162) gives eleven orbits and covers all four-sets. The argument does not need to know the order of the group.

For rational rank and to exclude stray torsion primes, the code applies each read to the columns of (A−7I)(A−2I), which is 50 times the spectral projector onto L over the rationals. Fraction-free elimination computes rank and a nonzero maximal minor. In every full-rank case that single minor has only the prime factors 2 and 5, so there are no other bad primes.

At p=2 and p=5 reduce the constraint A+3I modulo p⁴, tracking its column operations. There are 29 constraint pivots: all units at 2, and 21 units plus eight of valuation one at 5. After the reduction, a true integer-kernel element has its first 29 transformed coordinates zero modulo at least p³. The remaining 21 transformed coordinate axes describe precisely its reduction modulo p³: the lattice L is primitive, hence its reduction has p^(3·21) elements, exactly the size of that free 21-coordinate module. The code reads these last columns, and the relevant full-rank pivots all have valuation below three, so no ambiguous top digit enters the classification.

This concerns the actual finite Hoffman–Singleton graph and the physical sampling of its negative-return directions. It does not identify the signed transport lattice with the unsigned triangle lattice.

```js
const H=Array.from({length:50},()=>[]);function e(a,b){H[a].push(b);H[b].push(a)}
for(let i=0;i<5;i++)for(let x=0;x<5;x++){
e(5*i+x,5*i+(x+1)%5);e(25+5*i+x,25+5*i+(x+2)%5);
for(let j=0;j<5;j++)e(5*i+x,25+5*j+(x+i*j)%5)
}

const g=["00010203040m0n0o0k0l0j0f0g0h0i0b0c0d0e0a08090506070z101112130u0v0w0x0y0p0q0r0s0t191a1b1c1d1415161718","000115080z0f0g1c030x0r0t0e0d0c05060w0n1d0k0l130i160p0q0a0s0b0u100h0912040v180y0m19020o1b11141a17070j","00040302010c0b0a0e0d0o0n0m0l0k06050908070i0h0g0f0j191d1c1b1a0u0y0x0w0v14181716150p0t0s0r0q0z13121110","07060509080g0f0j0i0h00040302010e0d0c0b0a0n0m0l0k0o14181716150r0q0p0t0s131211100z1a191d1c1b0x0w0v0u0y","0100040y0v0j0f1b0l170d0s0n0o11070r0h12061c0a0b16091a0p1d0k05150z18080m0q140t0g0e020u030w0x1019130c0i"].map(s=>s.match(/../g).map(a=>parseInt(a,36)));
for(const a of g)for(let i=0;i<50;i++)for(let j=0;j<50;j++)if(H[i].includes(j)!==H[a[i]].includes(a[j]))throw Error("gen");
const ix=(a,b,c,d)=>a+b*(b-1)/2+c*(c-1)*(c-2)/6+d*(d-1)*(d-2)*(d-3)/24;
const seen=new Uint8Array(230300), orbits=[];
for(let d=3;d<50;d++)for(let c=2;c<d;c++)for(let b=1;b<c;b++)for(let a=0;a<b;a++){
 const u=[a,b,c,d], k=ix(...u);if(seen[k])continue;
 const o=[u];seen[k]=1;
 for(const v of o)for(const h of g){
  const w=v.map(i=>h[i]).sort((i,j)=>i-j), j=ix(...w);
  if(!seen[j]){seen[j]=1;o.push(w);}
 }
 orbits.push([u,o.length]);
}
function basis(p){
 const q=p**4, mod=x=>(x%q+q)%q;
 const A=H.map((r,i)=>H.map((_,j)=>(r.includes(j)?1:0)+3*(j===i)));
 const P=H.map((r,i)=>H.map((_,j)=>+(i===j)));
 const inv=v=>{for(let i=1;i<q;i++)if(v*i%q===1)return i;throw Error("nonunit")};
 let k=0;const depths=[];
 for(let d=1;d<q&&k<29;d*=p){
  while(k<29){
   let u=-1,v=-1;
   for(let i=k;i<50&&u<0;i++)for(let j=k;j<50;j++)if(A[i][j]/d%p){u=i;v=j;break;}
   if(u<0)break;
   [A[k],A[u]]=[A[u],A[k]];
   for(let i=0;i<50;i++)for(const M of [A,P])[M[i][k],M[i][v]]=[M[i][v],M[i][k]];
   const w=inv(A[k][k]/d);A[k]=A[k].map(x=>mod(w*x));
   for(let i=k+1;i<50;i++){const b=A[i][k]/d;if(b)A[i]=A[i].map((x,j)=>mod(x-b*A[k][j]));}
   for(let j=k+1;j<50;j++){
    const b=A[k][j]/d;
    if(b)for(let i=0;i<50;i++)for(const M of [A,P])M[i][j]=mod(M[i][j]-b*M[i][k]);
   }
   depths.push(d);k++;
  }
 }
 if(k!==29||A.some(r=>r.slice(k).some(Boolean)))throw Error("bad kernel");
 return {P:P.map(r=>r.slice(29)),q,depths};
}
function test(u,B,p){
 const {P,q}=B;const mod=x=>(x%q+q)%q;
 const V=new Set();
 for(const i of u)for(const j of H[i])V.add(50*Math.min(i,j)+Math.max(i,j));
 const A=Array.from(V,s=>P[Math.floor(s/50)].map((x,j)=>mod(x+P[s%50][j])));
 let k=0; const depths=[];
 const inv=v=>{for(let i=1;i<q;i++)if(v*i%q===1)return i;throw Error("nonunit")};
 for(let d=1;d<q&&k<21;d*=p)while(k<21){
  let u=-1,v=-1;
  for(let i=k;i<A.length&&u<0;i++)for(let j=k;j<21;j++)if(A[i][j]/d%p){u=i;v=j;break;}
  if(u<0)break;
  [A[k],A[u]]=[A[u],A[k]];for(const r of A)[r[k],r[v]]=[r[v],r[k]];
  const w=inv(A[k][k]/d);A[k]=A[k].map(x=>mod(x*w));
  for(let i=k+1;i<A.length;i++){const b=A[i][k]/d;if(b)A[i]=A[i].map((x,j)=>mod(x-b*A[k][j]));}
  depths.push(d);k++;
 }
 return depths;
}
const B2=basis(2),B5=basis(5);
const o=orbits.map(([u,n])=>[u,n,test(u,B2,2),test(u,B5,5)]);

const A=H.map((n,i)=>H.map((_,j)=>Number(n.includes(j))));
const P=A.map((r,i)=>r.map((x,j)=>H[i].reduce((s,k)=>s+A[k][j],0)-9*x+14*(i===j)));
function minor(W){
 let U=W.map(r=>r.map(BigInt)),k=0,prev=1n;
 while(k<U.length&&k<U[0].length){
  let a=-1,b=-1;
  for(let i=k;i<U.length&&a<0;i++)for(let j=k;j<U[0].length;j++)if(U[i][j]){a=i;b=j;break;}
  if(a<0)break;
  [U[k],U[a]]=[U[a],U[k]];for(const r of U)[r[k],r[b]]=[r[b],r[k]];
  const d=U[k][k];
  for(let i=k+1;i<U.length;i++)for(let j=k+1;j<U[0].length;j++){
   const v=d*U[i][j]-U[i][k]*U[k][j];if(v%prev)throw Error("division");
   U[i][j]=v/prev;
  }
  prev=d;k++;
 }
 return [k,String(prev)];
}
function edges(u){return [...new Set(u.flatMap(i=>H[i].map(j=>50*Math.min(i,j)+Math.max(i,j))))]}
function read(M,e){return M[Math.floor(e/50)].map((x,j)=>x+M[e%50][j])}
function rank2(W){let k=0;const A=W.map(r=>r.reduce((m,x,j)=>m|((x&1)<<j),0));for(let j=0;j<21;j++){
 let l=A.findIndex((x,i)=>i>=k&&(x>>j&1));if(l<0)continue;
 [A[k],A[l]]=[A[l],A[k]];
 for(let i=k+1;i<A.length;i++)if(A[i]>>j&1)A[i]^=A[k];k++;
}return k;}

const result={};
for(const [u,n,a,b] of o){
 const D=minor(edges(u).map(e=>read(P,e))), r=D[0];
 if(r<21){result["rank"+r]=(result["rank"+r]||0)+n;continue;}
 let det=BigInt(D[1]);if(!det)throw Error("zero full minor");
 for(const p of [2n,5n])while(det%p===0n)det/=p;
 if(det!==1n&&det!==-1n)throw Error("other bad prime");
 if(a.length!==21||b.length!==21||a.some(x=>x>4)||b.some(x=>x>5)||a.filter(x=>x>1).length!==1||b.filter(x=>x>1).length>1)throw Error("insufficient precision");
 const defect=a.reduce((s,x)=>s*x,1)*b.reduce((s,x)=>s*x,1);
 result[defect]=(result[defect]||0)+n;
}
if(JSON.stringify(result)!==JSON.stringify({2:97125,4:42000,10:6300,rank19:20125,rank20:64750}))
 throw Error(JSON.stringify(result));
if(B2.depths.some(x=>x!==1)||B5.depths.filter(x=>x===5).length!==8||
 B5.depths.some(x=>x!==1&&x!==5))throw Error("constraint pivots");
console.log(result);

```
