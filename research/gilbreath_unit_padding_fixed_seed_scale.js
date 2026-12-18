function main(){
const A=[0,17,30,55,257,337,410,484,487].map(BigInt),B=[0,17,25,62,250,345,407,484,487].map(BigInt);
const sum=x=>x.reduce((s,t)=>s+t,0n);
function read(x){
 let y=x.slice(1).map((v,i)=>v-x[i]),s="",R=[];
 while(y.length){
  R.push(y.at(-1));
  y=y.slice(1).map((v,i)=>{let d=v-y[i];s+=d>0n?"+":d<0n?"-":"0";return d<0n?-d:d});
 }
 return [s,R];
}
const D=read(A)[1].map((x,i)=>x-read(B)[1][i]);
if(String(D)!=="0,-3,11,23,44,-35,-14,-14")throw Error("edge");
function bin(n,k){let z=1n;for(let j=1n;j<=k;j++)z=z*(n-j+1n)/j;return z}
function H(L){return sum(D.map((x,i)=>x*bin(L+6n-BigInt(i),7n-BigInt(i))))}
for(let j=1n;j<=10080n;j++)if(10080n%j===0n&&H(j)===0n)throw Error("root");
function primes(n){
 let P=[];
 for(let x=3;x<=n;x+=2)if(!P.some(p=>p*p<=x&&x%p===0))P.push(x);
 return P.map(BigInt);
}
for(let L=1;L<=45;L++){
 const P=primes(2*(A.length+L)),M=21n,T=P.reduce((x,y)=>x*y,M);
 const U=A.map(x=>M*x),V=B.map(x=>M*x);
 for(let k=1;k<=L;k++){
  const S=sum(read(U)[1]),R=sum(read(V)[1]),m=S>R?S:R;
  const add=k===L?m+1n:T*(m/T+1n);
  U.push(U.at(-1)+add);V.push(V.at(-1)+add);
 }
 const [s,u]=read(U),[t,v]=read(V);
 if(s!==t||s.includes("0"))throw Error("tape");
 if(u.at(-1)!==1n&&v.at(-1)!==1n)throw Error("unit");
 const d=u.at(-1)-v.at(-1);
 if(d!==((-1n)**BigInt(L))*M*H(BigInt(L)))throw Error("apex gap");
 for(let r=1n;r<=4n;r++)if(sum(U.map(x=>x**r))!==sum(V.map(x=>x**r)))throw Error("moment");
 for(let p of P)if(BigInt(new Set([...U,...V].map(x=>x%p)).size)===p)throw Error("wheel");
}
return "Verified 45 widths, fixed original seed scale 21, and all possible positive integer roots.";
}
console.log(main());
