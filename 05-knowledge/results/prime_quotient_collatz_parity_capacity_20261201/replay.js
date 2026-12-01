"use strict";
function h(R) {
 const n=R.length, M=1<<n, d=new Uint32Array(M*n);
 for(let i=0;i<n;i++)d[(1<<i)*n+i]=1;
 for(let m=1;m<M;m++)for(let i=0;i<n;i++)if(d[m*n+i])
 for(let s=R[i]&~m;s;s&=s-1){let b=s&-s,j=31-Math.clz32(b);d[(m|b)*n+j]+=d[m*n+i];}
 return d.slice((M-1)*n).reduce((a,b)=>a+b,0);
}

const Q=[20,1,2,7,14], mod=(x,M)=>(x%M+M)%M;
function inflate(A,B){
 let L=[];for(let i=0;i<B.length;i++)for(let j=0;j<B[i].length;j++)L.push([i,j]);
 return L.map(([i,u])=>L.reduce((r,[j,v],k)=>r|((i===j?(B[i][u]>>v&1):(A[i]>>j&1))<<k),0));
}
const TT=k=>Array.from({length:k},(_,i)=>(1<<k)-(1<<(i+1)));
function tab(A,marks){
 const n=A.length,id=new Map(marks.map((v,i)=>[v,i])),full=(1<<n)-1;
 const fixed=full^marks.reduce((s,v)=>s|1<<v,0),R=new Map();
 function visit(last,S,rs){
  if((S&fixed)===fixed&&rs.every(x=>x>0)){
   let k=rs.join(",");R.set(k,(R.get(k)??0n)+1n);
  }
  for(let v=0;v<n;v++)if(last<0||A[last]>>v&1){
   if(!(fixed>>v&1)){
     let i=id.get(v);if(rs[i]===n)continue;
     rs[i]++;visit(v,S,rs);rs[i]--;
   } else if(!(S>>v&1))visit(v,S|(1<<v),rs);
  }
 }
 visit(-1,0,Array(marks.length).fill(0));return [...R].map(([k,v])=>[k.split(",").map(Number),v]);
}
function pow(a,k,M){let b=1n;while(k){if(k&1)b=b*a%M;a=a*a%M;k>>=1;}return b;}
function choose(n,k){let a=1n;for(let i=1;i<=k;i++)a=a*BigInt(n-i+1)/BigInt(i);return a;}
function covers(P,r,M){
 let c=0n;for(let i=0;i<=r;i++)c+=((r-i)%2?-1n:1n)*choose(r,i)*P(BigInt(i),M);
 return mod(c,M);
}
function evalPairs(T,P,Q,M){
 return mod(T.reduce((a,[[r,s],c])=>a+c*covers(P,r,M)*(s?covers(Q,s,M):1n),0n),M);
}
const plain=k=>(q,M)=>pow(q,k,M), tr=k=>(q,M)=>pow(q,k-3,M)*q*(q*q+2n)%M;
const bank=(k,t)=>(q,M)=>pow(q,k-4*t,M)*pow(q*q*(q*q+4n)%M,t,M)%M;
function req(x){if(!x)throw Error("failed check");}
function key(x){return JSON.stringify(x,(_,y)=>typeof y==="bigint"?String(y):y);}
const T=tab(Q,[0]),U=tab(Q,[0,2]);
req(key(T.sort((a,b)=>a[0][0]-b[0][0]))==='[[[1],"9"],[[2],"10"],[[3],"2"]]');
for(let k=1;k<=7;k++){
 const B=Q.map(()=>[0]);B[0]=TT(k);
 req(BigInt(h(inflate(Q,B)))===-5n+4n*2n**BigInt(k)+2n*3n**BigInt(k));
}
for(let k=2;k<=5;k++)for(let l=2;l<=5;l++){
 const B=Q.map(()=>[0]);B[0]=TT(k);B[2]=TT(l);
 req(BigInt(h(inflate(Q,B)))===evalPairs(U,plain(k),plain(l),2n**55n));
}
const result=[];
for(let m=4;m<=9;m++){
 const M=2n**BigInt(m),N=2**(m-3),S=new Set();
 for(let j=0;j<N;j++){const z=mod(-5n+2n*pow(3n,m+j,M),M);req(z%16n===1n||z%16n===13n);S.add(z);}
 req(S.size===N);
}
for(let m=2;m<=8;m++){
 const M=2n**BigInt(m),L=2**m, seen=new Set();
 for(let b=0;b<=1;b++)for(let t=0;t<2**(m-2);t++){
  let z=evalPairs(U,b?tr(3):plain(3),bank(L,t),M);req(z%2n===1n);seen.add(z);
 }
 req(seen.size===2**(m-1));result.push([m,seen.size]);
}
console.log(key({skeleton:U,depthChecks:result}));
