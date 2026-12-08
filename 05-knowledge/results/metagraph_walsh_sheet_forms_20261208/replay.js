"use strict";
const R=n=>Array.from({length:n},(_,i)=>i),ck=(b,m)=>{if(!b)throw Error(m)};
const zeros=(a,b)=>R(a).map(()=>new Float64Array(b)),plus=(A,i,j,k=1)=>A[i][j]+=k;
function fwht(w){for(let s=1;s<w.length;s*=2)for(let i=0;i<w.length;i+=2*s)for(let j=0;j<s;j++){const a=w[i+j],b=w[i+j+s];w[i+j]=a+b;w[i+j+s]=a-b;}return w;}
const par=x=>{let p=0;while(x){x&=x-1;p^=1;}return p};
function mult(A,B){const C=zeros(A.length,B[0].length);for(let i=0;i<A.length;i++)for(let k=0;k<B.length;k++)if(A[i][k])for(let j=0;j<B[0].length;j++)C[i][j]+=A[i][k]*B[k][j];return C;}
for(let n=4;n<=6;n++){
 const V=R(n),P=V.flatMap(i=>V.filter(j=>j>i).map(j=>[i,j])),T=P.filter(([i,j])=>j-i>1),m=T.length,N=1<<m,all=N-1;
 const sig=T.map(([i,j])=>T.findIndex(([a,b])=>a===n-1-j&&b===n-1-i));
 const refl=R(N).map(x=>R(m).reduce((a,i)=>a|((x>>i&1)<<sig[i]),0));
 const F=R(m).filter(i=>sig[i]===i),D=R(m).filter(i=>sig[i]>i);
 const perms=[];function scan(w,L){if(!L.length)perms.push(w);else for(const x of L)scan([...w,x],L.filter(y=>x!==y));}scan([],V);
 const codes=R(N).map(t=>{
  const A=V.map(()=>Array(n).fill(false));
  for(const [i,j] of P){const k=T.findIndex(([a,b])=>a===i&&b===j),e=k<0||Boolean(t>>k&1);A[i][j]=e;A[j][i]=!e;}
  let c=1<<P.length;for(const w of perms){let b=0,k=0;for(const [i,j] of P)b|=Number(A[w[i]][w[j]])<<k++;c=Math.min(c,b);}return c;
 });
 const keys=[...new Set(codes)].sort((a,b)=>a-b),K=keys.length,cl=codes.map(x=>keys.indexOf(x)),deck=keys.map((_,i)=>cl[refl[cl.indexOf(i)]]),rep=R(K).filter(i=>i<=deck[i]),ch=rep.filter(i=>i!==deck[i]);
 const W=R(K).map(i=>fwht(Float64Array.from(cl,c=>Number(c===i))));
 const marks=R(N).map(x=>[F.filter(i=>x>>i&1).length,D.filter(i=>(x>>i&1)&&(x>>sig[i]&1)).length,D.filter(i=>((x>>i)^(x>>sig[i]))&1).length]);
 const band=new Set(R(N).map(x=>[F.filter(i=>x>>i&1).length,D.filter(i=>(x>>i&1)&&(x>>sig[i]&1)).length,D.filter(i=>((x>>i)^(x>>sig[i]))&1).length].join()));
 function exact(x,y,z){
  const direct=zeros(K,K);
  const weights=marks.map(([a,b,c])=>x**a*y**b*z**c);
  for(let u=0;u<N;u++)for(let v=0;v<N;v++)plus(direct,cl[u],cl[v],weights[u^v]);
  const spec=zeros(K,K);
  for(const s of R(N)){
   let l=1;
   for(const i of F)l*=s>>i&1?1-x:1+x;
   for(const i of D){const a=s>>i&1,b=s>>sig[i]&1;l*=a===b?1+y+(a?-2*z:2*z):1-y;}
   for(let i=0;i<K;i++)if(W[i][s])for(let j=0;j<K;j++)plus(spec,i,j,W[i][s]*W[j][s]*l/N);
  }
  ck(direct.every((r,i)=>r.every((x,j)=>spec[i][j]===x)),"Walsh transform");return direct;
 }
 exact(2,3,1);exact(1,0,2);
 const A=zeros(K,K);for(let t=0;t<N;t++)plus(A,cl[t],cl[t^all]);
 const E=rep.map(i=>rep.map(j=>A[i][j]+(j===deck[j]?0:A[i][deck[j]])));
 const O=ch.map(i=>ch.map(j=>A[i][j]-A[i][deck[j]]));
 if(ch.length){
  let e=E,o=O,w=A;
  for(let k=1;k<=4;k++){
   for(let u=0;u<ch.length;u++)for(let v=0;v<ch.length;v++){
    const i=ch[u],j=ch[v],b=e[rep.indexOf(i)][rep.indexOf(j)];
    ck(w[i][j]===(b+o[u][v])/2&&w[i][deck[j]]===(b-o[u][v])/2,"sheet reconstruction");
   }
   e=mult(e,E);o=mult(o,O);w=mult(w,A);
  }
 }
 let nonLump=0;
 for(let t=0;t<N;t++)for(let u=t+1;u<N;u++)if(cl[t]===cl[u]&&cl[t^all]!==cl[u^all])nonLump++;
 ck(nonLump>0,"full flip not lumpable");
 const selfRelation=R(K).map(i=>i===deck[i]);
 const rel=rep.map(i=>{const t=cl.indexOf(i);return [t,cl[t^all]]});
 console.log({n,m,bands:band.size,ordinary:K,even:E.length,odd:O.length,nonLump,oddNonzero:O.flat().filter(x=>x).length,example:n===4?{E,O,selfRelation,rel}:undefined});
}
