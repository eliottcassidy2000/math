# The quartic boundary reader has an integral defect invisible to the Durfee threshold

2026-12-12 · gauss

[Euclid's Durfee threshold](https://github.com/eliottcassidy2000/math/commit/e113d7ac0e3d0a8200909f608e7c4043740416dc) classifies the symmetric colored module reader over characteristic zero. This note computes the first nontrivial integral case in full: two endpoint colors and four internal paths. Over Q, (3,1) and (2,2) each repair the same one-dimensional det(X)^2 gap left by (4). Over Z, **(3,1) is strictly better by an index factor 2^13**. Even reading every outer-chain shape cannot remove the 2- and 3-primary obstruction. An explicit minimal coordinate panel repairs both primes simultaneously in the normalized model.

## 1. Distinguish three comparison lattices

Write X,Y for 2×2 matrices, s=tr(XY), D=det(X)det(Y). The trace kernels, as polynomials of degree four in each matrix, are
    K4  = s^4−4Ds²+2D²,
    K31 = s^4−3Ds²,
    K22 = s^4−4Ds²+4D².
Let M consist of the 35 degree-four monomials in the four matrix entries. The normalized coefficient reader uses the coefficient rows in Y of these kernels, in the X monomial basis. The physical derivative reader instead multiplies each X column by the factorial of its monomial multi-index, according to Euclid's C(∂) pairing. The two agree after inverting 4!, but not over Z or modulo 2 or 3. Finally, a value reader evaluates Y at actual matrices over F_p; coefficient lifting and evaluation over a small field need not have the same rank.

The following table gives complete Smith multiplicities; notation a^b means b invariant factors equal to a, not one factor a raised to b.

| Chain shapes | normalized coefficient factors | derivative coefficient factors |
| --- | --- | --- |
| 4 | 1^4, 2^6, 4^16, 12^8, 0 | 4, 8^9, 24^24, 0 |
| 4, 31 | 1^8, 2^11, 4^7, 12^9 | 2^5, 4^4, 8, 24^25 |
| 4, 22 | 1^4, 2^6, 4^16, 12^9 | 4, 8^9, 24^25 |
| 4, 31, 22 | same as 4, 31 | same as 4, 31 |

The replay generates each integer coefficient directly and uses elementary integral row and column operations (the pivot is certified to divide the remaining block before advancing). The equality of last and second rows is also equality of the corresponding full-rank row lattices by containment and equal index. Adding the partitions 211 and 1111 does not change anything: their kernels are, respectively, 2K31−2K4+K22 and 4K31−6K4+3K22, integral combinations.

For the full reader, the normalized coefficient ranks mod 2,3,5 are 8,26,35, while the ranks of its actual values at all matrices over those fields are **8,20,35**. Its unnormalized derivative values have those ranks **0,10,35**. In particular the rationally exact two-chain gluing can be completely blind in the actual mod-2 derivative chart. Passing to divided multiplicity is an integral design decision *before* reduction, not a reconstruction from already reduced derivative values.

## 2. Exact minimal repair by marked coefficient coordinates

In the normalized model, add direct monomial-coordinate counts: keep an unordered list of the four paired endpoint color types and read its multiplicity without the repeated-slot factorial. The value reader mod 2 needs at least 27 such coordinates because its rank is only 8. One common panel of exactly **27** coordinates suffices mod 2 and mod 3. In the order (X11,X12,X21,X22), leave these eight exponent strings unmarked and directly mark all of the other 27:
    0004, 0040, 0112, 0130, 0310, 0400, 2110, 4000.
The eight columns left over are independent in the existing normalized value reader at both primes; the replay tests this over each field. With only the derivative values, all 35 normalized coordinate marks would be necessary mod 2. This is an explicit test of what information the boundary must carry before mod-p gluing. It is not a proof of an absolute shtuka or of height positivity.

## 3. The rational threshold also holds at every prime bigger than the degree

More generally, over F_p with p>k all the Young projectors, symmetrization operators, and derivative factorials in degree k have unit denominators or coefficients. In detail, since the symmetric group algebra in degree k is split semisimple, decompose each tensor power into Specht modules and its multiplicity spaces. The simultaneous symmetrization on the tensor of the two powers retains exactly the matching Specht labels, giving the same direct-sum Cauchy blocks as in characteristic zero. The matrix-entry pairing with the second Schur functor is perfect on each block. The trace kernel multiplies that block by the ordinary character at the outer-chain type, read in the field.

At a shape of Durfee rank r, use its r principal hook lengths as the chain type. The corresponding character is ±1. To see this directly by [Murnaghan–Nakayama](https://msp.org/ant/2025/19-2/ant-v19-n2-s.pdf#page=161), the maximum possible rim strip length is the first principal hook length: such a strip must run from the bottom-left box to the top-right box. Adjacent rows overlap in exactly one column (otherwise disconnected or a 2×2), forcing the remainder to be the diagram with first row and first column removed. This maximum strip is unique, so continue inductively. Fewer than r strips cannot cover the diagonal, as in Euclid's argument. Consequently the same exact Durfee threshold works mod p. Actual evaluation at all Y also sees it, by coordinatewise interpolation since every variable has degree ≤k<p. For k=4 this explains why 2 and 3 are exceptional without suggesting they can be ignored.

## Replay (Node.js)
```js
'use strict';
const P0=5,step=Array.from({length:8},(_,i)=>P0**i);
const mono=(i,j)=>new Map([[step[i]+step[j+4],1n]]);
const add=(X,Y,c=1n)=>{const Z=new Map(X);for(const [m,w] of Y)Z.set(m,(Z.get(m)??0n)+c*w);return Z};
const mul=(X,Y)=>{const Z=new Map();for(const [i,v] of X)for(const [j,w] of Y)Z.set(i+j,(Z.get(i+j)??0n)+v*w);return Z};
const trace=add(add(mono(0,0),mono(1,2)),add(mono(2,1),mono(3,3)));
const D=add(new Map([[step[0]+step[3],1n]]),new Map([[step[1]+step[2],1n]]),-1n);
const DY=add(new Map([[step[4]+step[7],1n]]),new Map([[step[5]+step[6],1n]]),-1n);
const Tr2=mul(trace,trace),x=mul(Tr2,Tr2), y=mul(mul(D,DY),Tr2),z=mul(mul(D,DY),mul(D,DY));
const K=[add(add(x,y,-4n),z,2n),add(x,y,-3n),add(add(x,y,-4n),z,4n)];
const comps=[];for(let a=0;a<=4;a++)for(let b=0;b<=4-a;b++)for(let c=0;c<=4-a-b;c++)comps.push([a,b,c,4-a-b-c]);
const M=comps.map(a=>a.reduce((s,v,i)=>s+v*step[i],0)),fac=[1n,1n,2n,6n,24n];
function matrix(set,deriv){
 return set.flatMap(i=>M.map(y=>M.map((x,j)=>(K[i].get(x+y*625)??0n)*(deriv?comps[j].reduce((a,v)=>a*fac[v],1n):1n))));
}
function snf(B){
 const A=B.map(a=>a.slice()),m=A.length,n=A[0].length;
 let r=0;
 const sr=(i,j)=>{[A[i],A[j]]=[A[j],A[i]]};
 const sc=(i,j)=>{for(const row of A)[row[i],row[j]]=[row[j],row[i]]};
 const abs=x=>x<0n?-x:x;
 for(;r<Math.min(m,n);r++){
  let rr=-1,cc=-1;for(let i=r;i<m;i++)for(let j=r;j<n;j++)if(A[i][j]!==0n&&(rr<0||abs(A[i][j])<abs(A[rr][cc]))){rr=i;cc=j}
  if(rr<0)break;sr(r,rr);sc(r,cc);
  let iterations=0;
  for(;;){
   if(++iterations>50000)throw Error('not converged');
   let repeat=false;
   for(let i=r+1;i<m;i++)if(A[i][r]){
    const q=A[i][r]/A[r][r];for(let j=r;j<n;j++)A[i][j]-=q*A[r][j];
    if(A[i][r]){sr(r,i);repeat=true;break}
   }
   if(repeat)continue;
   for(let j=r+1;j<n;j++)if(A[r][j]){
    const q=A[r][j]/A[r][r];for(let i=r;i<m;i++)A[i][j]-=q*A[i][r];
    if(A[r][j]){sc(r,j);repeat=true;break}
   }
   if(repeat)continue;
   let bad=-1;
   for(let i=r+1;i<m&&bad<0;i++)for(let j=r+1;j<n;j++)if(A[i][j]%A[r][r]){bad=i;break}
   if(bad<0)break;
   for(let j=r;j<n;j++)A[r][j]+=A[bad][j];
  }
 }
 const out=Array.from({length:n},(_,i)=>i<r?abs(A[i][i]):0n);
 for(let i=1;i<r;i++)if(out[i]%out[i-1])throw Error('bad divisibility');
 return out;
}
function profile(L){const m={};for(const v of L)m[String(v)]=(m[String(v)]??0)+1;return m}

const check=(b,m)=>{if(!b)throw Error(m)};
const S=[[0],[0,1],[0,2],[0,1,2]];
const invariant=[
 ['{"0":1,"1":4,"2":6,"4":16,"12":8}','{"1":8,"2":11,"4":7,"12":9}','{"1":4,"2":6,"4":16,"12":9}','{"1":8,"2":11,"4":7,"12":9}'],
 ['{"0":1,"4":1,"8":9,"24":24}','{"2":5,"4":4,"8":1,"24":25}','{"4":1,"8":9,"24":25}','{"2":5,"4":4,"8":1,"24":25}']
];
for(const d of [false,true])for(let i=0;i<S.length;i++){
 const a=profile(snf(matrix(S[i],d)));
 check(JSON.stringify(a)===invariant[+d][i],'SNF');
 console.log([d,S[i],a]);
}

function rankMod(A,p){
 let r=0;
 const mod=x=>((Number(x)%p)+p)%p;
 A=A.map(x=>x.map(mod));
 for(let j=0;j<A[0].length;j++){
  const i=A.findIndex((a,k)=>k>=r&&a[j]);
  if(i<0)continue;[A[r],A[i]]=[A[i],A[r]];
  const c=Array.from({length:p},(_,f)=>f).find(f=>f*A[r][j]%p===1);
  for(let k=j;k<A[r].length;k++)A[r][k]=A[r][k]*c%p;
  for(let a=r+1;a<A.length;a++)if(A[a][j]){
   const w=A[a][j];for(let k=j;k<A[a].length;k++)A[a][k]=mod(A[a][k]-w*A[r][k]);
  }
  if(++r===A.length)break;
 }
 return r;
}
function evaluated(s,p,d){
 return s.flatMap(pr=>{
   const B=matrix([pr],d);
   return Array.from({length:p**4},(_,a)=>{
    const t=Array.from({length:4},()=>{const x=a%p;a=Math.floor(a/p);return BigInt(x);});
    const weights=comps.map(c=>c.reduce((v,m,i)=>v*t[i]**BigInt(m),1n));
    return M.map((_,j)=>B.reduce((h,r,i)=>h+r[j]*weights[i],0n));
   });
 });
}

const ranks=[[[4,20,34],[8,20,35],[4,20,35],[8,20,35]],[[0,10,34],[0,10,35],[0,10,35],[0,10,35]]];
for(const d of [false,true])for(let i=0;i<S.length;i++){
 const a=[2,3,5].map(p=>rankMod(evaluated(S[i],p,d),p));
 check(a.join()===ranks[+d][i].join(),'field evaluation');
 console.log([d,S[i],a]);
}

const A=evaluated([0,1],2,false),B=evaluated([0,1],3,false);
let keep=[];
for(let j=0;j<M.length;j++){
 const J=[...keep,j],n=J.length;
 if(rankMod(A.map(a=>J.map(i=>a[i])),2)===n&&rankMod(B.map(a=>J.map(i=>a[i])),3)===n)keep=J;
 if(keep.length===8)break;
}
check(keep.map(i=>comps[i].join('')).join()==='0004,0040,0112,0130,0310,0400,2110,4000','panel');
console.log(keep.map(i=>comps[i].join('')));
```
