"use strict";
function h(R) {
 const n=R.length, M=1<<n, d=new Uint32Array(M*n);
 for(let i=0;i<n;i++)d[(1<<i)*n+i]=1;
 for(let m=1;m<M;m++)for(let i=0;i<n;i++)if(d[m*n+i])
 for(let s=R[i]&~m;s;s&=s-1){let b=s&-s,j=31-Math.clz32(b);d[(m|b)*n+j]+=d[m*n+i];}
 return d.slice((M-1)*n).reduce((a,b)=>a+b,0);
}


function slots(A,Q){
 const n=A.length,F=1<<n, d=new Float64Array(F*n), H=new Float64Array(F);H[0]=1;
 for(let i=0;i<n;i++)d[(1<<i)*n+i]=1;
 for(let m=1;m<F;m++)for(let i=0;i<n;i++)if(d[m*n+i]){
  const x=d[m*n+i];H[m]+=x;
  for(let s=A[i]&~m;s;s&=s-1){let b=s&-s,j=31-Math.clz32(b);d[(m|b)*n+j]+=x;}
 }
 let P=H, out=[0,H[F-1]];
 for(let q=2;q<=Q;q++){
  const next=new Float64Array(F);
  for(let m=0;m<F;m++)for(let s=m;;s=(s-1)&m){next[m]+=H[s]*P[m^s];if(!s)break;}
  P=next;out.push(P[F-1]);
 }return out;
}
const trim=A=>{while(A.length&&A.at(-1)===0n)A.pop();return A;};
const mulq=(A,n=1)=>Array(n).fill(0n).concat(A);
const pkey=P=>P.join(",");
const plusAt=(P,k,x)=>{while(P.length<=k)P.push(0n);P[k]+=x;};
function choose(n,k){let a=1n;for(let j=1;j<=k;j++)a=a*BigInt(n-j+1)/BigInt(j);return a;}
function W(P){
 const Q=[];
 for(let i=0;i<P.length;i++)if(P[i]){
  plusAt(Q,i+2,P[i]);
  for(let j=1;j<=i;j+=2)plusAt(Q,i-j+1,2n*choose(i,j)*P[i]);
 }
 return trim(Q);
}
function undoW(Q){
 let P=[],R=Q.slice();
 while(R.length>2){
  const i=R.length-3,a=R.at(-1);plusAt(P,i,a);
  W([...Array(i).fill(0n),a]).forEach((x,j)=>plusAt(R,j,-x));trim(R);
 }
 if(R.length)throw Error("not in operator image");return trim(P);
}
function decode(P){
 let out="";
 while(P.filter(x=>x!==0n).length>1){
   const d=P.findIndex(x=>x!==0n),b=P[d]%4n;
   if(b!==0n&&b!==2n)throw Error("invalid lowest coefficient");
   const s=d-(b===2n?1:2);
   if(s<0)throw Error("invalid lowest degree");
   out="W"+"S".repeat(s)+out;
   P=undoW(P.slice(s));
 }
 if(P.length<2||P.at(-1)!==1n)throw Error("bad initial chain");
 return "S".repeat(P.length-2)+out;
}
function read(P,q){q=BigInt(q);return P.reduceRight((a,b)=>a*q+b,0n);}
function build(A,x){
 let n=A.length, all=(1<<n)-1;
 if(x==="S")return A.map(r=>r|1<<n).concat([0]);
 return A.map(r=>r|1<<n).concat([1<<(n+1),all]);
}
function run(){
 const seen=new Set(),by=Array(13).fill(0),sameHeight=new Map();let rounds=0;
 function visit(P,A,word){
   if(seen.has(pkey(P))||decode(P)!==word||read(P,1)!==BigInt(h(A)))throw Error("inverse error");
   seen.add(pkey(P));by[A.length]++;
   let id=[A.length,read(P,1)].join(",");
   if(!sameHeight.has(id))sameHeight.set(id,[]);sameHeight.get(id).push(word);
   if(A.length<=8){let a=slots(A,4);for(let q=1;q<=4;q++)if(BigInt(a[q])!==read(P,q))throw Error("literal slots");rounds++;}
   if(A.length+1<=12)visit(mulq(P),build(A,"S"),word+"S");
   if(A.length+2<=12)visit(W(P),build(A,"W"),word+"W");
 }
 visit([0n,1n],[0],"");
 if(String(by.slice(1))!=="1,1,2,3,5,8,13,21,34,55,89,144")throw Error("order counts");
 const shared=[...sameHeight].find(([_,words])=>words.length>1&&words.every(w=>w.endsWith("W")))??null;
 console.log({orderCounts:by.slice(1),literalSlotChecks:4*rounds,shared});
}
run();


const samples=[[210,52,153,51,32,69,158,58],[158,164,168,50,38,65,159,56]];
const actual=samples.map(A=>[slots(A,3).slice(1),h(build(A,"W")),h(build(build(A,"W"),"W"))]);
if(JSON.stringify(actual)!=="[[[345,5640,45225],5985,118305],[[345,5640,44505],5985,116865]]")throw Error("slot collision");
const twoNines=[[6,4,8,19,7],[2,4,9,19,7]].map(A=>slots(A,5));
if(String(twoNines[0])!==String(twoNines[1]))throw Error("nine cover polynomials");
console.log({actual,twoNines});