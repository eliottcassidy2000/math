"use strict";
const assert=(x,m)=>{if(!x)throw Error(m)};
const mod=x=>(x%1009+1009)%1009;
const inv=x=>{for(let i=1;i<1009;i++)if(mod(x*i)===1)return i;throw Error("no inverse")};
const eye=n=>Array.from({length:n},(_,i)=>Array.from({length:n},(_,j)=>+(i===j)));
const tr=A=>A[0].map((_,j)=>A.map(r=>r[j]));
const mul=(A,B)=>A.map(r=>tr(B).map(c=>mod(c.reduce((z,x,j)=>z+x*r[j],0))));
function inverse(A){const n=A.length,M=A.map((r,i)=>r.concat(eye(n)[i]));for(let j=0;j<n;j++){
 let q=M.findIndex((r,i)=>i>=j&&r[j]);if(q<0)return null;[M[q],M[j]]=[M[j],M[q]];
 const f=inv(M[j][j]);M[j]=M[j].map(x=>mod(x*f));
 for(let i=0;i<n;i++)if(i!==j){const a=M[i][j];M[i]=M[i].map((x,k)=>mod(x-a*M[j][k]))}}
 return M.map(r=>r.slice(n));}
const G=(S,w)=>S.map((r)=>S.map((c)=>r.reduce((z,x,j)=>z+x*c[j]*w[j],0)));
const eq=(x,y)=>JSON.stringify(x)===JSON.stringify(y);
let seed=372, boards=0, columns=0;
function rnd(){seed=(Math.imul(seed,1664525)+1013904223)>>>0;return seed>>>31}
for(const n of [2,4,6,8,10,12])for(let s=0;s<(n===4?64:50);s++){
 const I=eye(n),S=I.map(r=>r.map(()=>0));let b=0;
 for(let i=0;i<n;i++)for(let j=i+1;j<n;j++){S[i][j]=2*(n===4?(s>>b++&1):rnd())-1;S[j][i]=-S[i][j]}
 const C=n*(n+1)+1,W=G(S,I.map((_,i)=>i+1)),H=G(S,I.map(()=>1)),F=G(S,I.map((_,i)=>C+i+1));
 const W1=F.map(r=>r.map(x=>x-C*Math.round(x/C))),H1=F.map(r=>r.map(x=>Math.round(x/C)));
 assert(eq(W,W1)&&eq(H,H1),"single integer Gram");
 const K=inverse(H.map(r=>r.map(mod)));if(!K)continue;
 const L=mul(W,K);
 for(let j=0;j<n;j++){
  let P=I;
  for(let l=0;l<n;l++)if(l!==j)P=mul(P,L.map((r,a)=>r.map((x,b)=>mod((x-(l+1)*I[a][b])*inv(j-l)))));
  const PjG=mul(P,H);assert(eq(PjG,S.map(r=>S.map(c=>mod(r[j]*c[j])))),"column recovered");columns++;
 }boards++;
}
const rows=[124,229,248,370,930,1984,1936,1801,1543,1039,31], B=rows.map(a=>Array.from({length:11},(_,i)=>a>>i&1));
const T=[Array.from({length:12},(_,i)=>+(i>0)),...B.map(r=>[0,...r])],U=[T[0],...tr(B).map(r=>[0,...r])];
assert(eq(G(T,Array(12).fill(1)),G(U,Array(12).fill(1))),"collision row Gram");
assert(eq(G(tr(T),Array(12).fill(1)),G(tr(U),Array(12).fill(1))),"collision col Gram");
function sig(A){return A.map(r=>{const N=r.flatMap((v,i)=>v?[i]:[]);let t=0;for(let i=0;i<N.length;i++)for(let j=i+1;j<N.length;j++)for(let k=j+1;k<N.length;k++){const z=A[N[i]][N[j]]+A[N[j]][N[k]]+A[N[k]][N[i]];if(z===0||z===3)t++}return t}).sort((a,b)=>a-b)}
assert(!eq(sig(B),sig(tr(B)))&&B.every(r=>r.reduce((a,b)=>a+b)===5),"asymmetric regular module");
console.log(JSON.stringify({boards,columns,neighborhoodTriangles:[sig(B),sig(tr(B))]}));
let binary=0;
for(let n=1;n<=8;n++)for(let trial=0;trial<30;trial++){
 const A=eye(n).map(r=>r.map(()=>0));
 for(let i=0;i<n;i++)for(let j=i+1;j<n;j++){A[i][j]=rnd();A[j][i]=1-A[i][j]}
 const D=Array.from({length:n},(_,i)=>i+1),C=n*(n+1)/2+1;
 const F=G(A,D.map(x=>x+C)),H=F.map(r=>r.map(x=>Math.floor(x/C))),W=F.map(r=>r.map(x=>x%C));
 assert(eq(H,G(A,D.map(()=>1)))&&eq(W,G(A,D)),'packed binary');
 const aug=(M,b)=>[...M.map((r,i)=>r.concat(M[i][i])),M.map((r,i)=>r[i]).concat(b)];
 const Hg=aug(H,n),Wg=aug(W,C-1);let p=null,idx;
 for(let k=0;k<=n&&!p;k++){idx=Array.from({length:n+1},(_,i)=>i).filter(i=>i!==k);p=inverse(idx.map(i=>idx.map(j=>mod(Hg[i][j]))))}
 if(!p)continue;
 const L=mul(idx.map(i=>idx.map(j=>Wg[i][j])),p),I=eye(n);
 for(let j=0;j<n;j++){
  let P=I;
  for(let l=0;l<n;l++)if(l!==j)P=mul(P,L.map((r,a)=>r.map((x,b)=>mod((x-(l+1)*I[a][b])*inv(j-l)))));
  const R=mul(P,idx.map(i=>Hg[i])),q=R.findIndex(r=>r[n]===1);
  assert(q>=0&&eq(R[q],A.map(r=>r[j]).concat(1)),'exact binary column');
 }
 binary++;
}
console.log(JSON.stringify({binaryRecovered:binary}));