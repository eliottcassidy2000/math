
const ck=(a,m)=>{if(!a)throw Error(m)};
const mod=(x,m)=>(x%m+m)%m;
function graph(N,r){
 let G=Array.from({length:2*N},(_,k)=>{let x=k%N,s=k>=N?N:0,d=s?r:1;return [s+mod(x+d,N),s+mod(x-d,N),N-s+x]});
 function dist(v,parity){
  let n=G.length,D=Array(parity?2*n:n).fill(-1),q=[v];D[v]=0;
  for(let p=0;p<q.length;p++){
   let u=q[p],s=parity&&u<n?n:0;
   for(let w of G[u%n])if(D[s+w]<0){D[s+w]=D[u]+1;q.push(s+w)}
  }
  return D
 }
 let girths=[dist(0,true)[2*N],dist(N,true)[3*N]],diameter=Math.max(...dist(0,false),...dist(N,false));
 return {N,r,girths,diameter}
}
let graphs=[graph(5,2),graph(65,8),graph(65,18)];
ck(graphs.map(x=>x.girths[0]).join(",")==="5,11,13","odd girth");
function fold(A,M,d){
 let w=(A,M)=>Array.from({length:M},(_,j)=>mod((j%2===0?-j/2:(j+1)/2)*A,M));
 let x=w(A,M),z=w(A,d);
 ck(new Set(x).size===M,"Hamilton path");
 for(let i=1;i<M;i++){let s=x[i]+x[i-1];ck(s===A||s===M||s===A+M,"physical square sum")}
 for(let i=0;i<M;i++){let j=i%d,flip=(i/d|0)%2;ck(x[i]%d===z[flip?d-1-j:j],"fold exact")}
 return {M,A,d,blocks:M/d,ends:[x[1],x.at(-1)],endQuotient:x.at(-1)%d}
}
const folds=[fold(256,3969,49),fold(1089,3136,49)];
function order(d){let s=17%d,q=13%d,j=0;
 do{[s,q]=[(3*s+4*q)%d,(2*s+3*q)%d];j++}while(s!==17%d||q!==13%d);
 return j}
ck([4,5,49,980].map(order).join(",")==="2,6,21,42","Pell periods");
let pell=[],s=17n,q=13n;
for(let j=0;j<=126;j++){
 if(j%42===0){
  const E=(s-7n)/2n,F=(s+7n)/2n,C=5n*q;
  const B1=3n*E+4n*F,B2=4n*E+3n*F;
  ck(B1*B1+(3n*F-4n*E)**2n===C*C&&B2*B2+(3n*E-4n*F)**2n===C*C,"compose both primitive triples");
  ck(B1-B2===7n&&C*C%49n===11n,"same literal quotient");
  pell.push({j,digits:C.toString().length,blockParity:[Number(B1/7n%2n),Number(B2/7n%2n)]});
 }
 [s,q]=[3n*s+4n*q,2n*s+3n*q]
}
const R="000010011",S="000001011";
function affine(w){let a=1n,b=0n,d=1n;for(let c of w){if(c==="1"){a*=3n;b=3n*b+d}d*=2n}return [a,b,d]}
function exg(a,b){if(!b)return [a,1n,0n];let [g,x,y]=exg(b,a%b);return [g,y,x-a/b*y]}
const bmod=(x,m)=>(x%m+m)%m, inv=(a,m)=>bmod(exg(a,m)[1],m);
for(let [w,b] of [[R,0n],[S,11n]]){let [a,c,d]=affine(w);ck(a===27n&&d===512n&&bmod(a*inv(d,49n),49n)===48n&&bmod(c*inv(d,49n),49n)===b,"reflection coefficients")}
for(let k=1;k<9;k++)for(let o=0;o<=k;o++)ck(bmod(3n**BigInt(o)+2n**BigInt(k),49n)!==0n,"shortest");
let words=Array.from({length:98},(_,i)=>i%2?S:R),[a,b,d]=affine(words.join(""));
const residue=bmod(-b*inv(a,d),d),j=bmod((residue-49n)*inv(147n,d),d)+d,seed=65n+196n*j;
function iter(n,w){for(let bit of w){ck(Number(n&1n)===Number(bit),"parity certificate");n=bit==="0"?n/2n:(3n*n+1n)/2n}return n}
let x=iter(seed,"10"),start=x;
for(let w of words){
 let y=iter(x,w);ck(y<x&&y%49n===bmod((w===R?0n:11n)-x,49n),"literal decreasing shadow");
 x=y
}
ck(x<start&&x%49n===start%49n,"coarse complete return");
console.log(JSON.stringify({graphs,folds,pell,collatz:{packets:98,seedDigits:seed.toString().length,finalDigits:x.toString().length}}));
