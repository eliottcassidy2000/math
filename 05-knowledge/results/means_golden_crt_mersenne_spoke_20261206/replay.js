'use strict';
const ok=(b,s)=>{if(!b)throw Error(s)};
function h(A){let s=1n;for(const t of A){if(t>=2)s+=1n<<BigInt(t-1);for(const a of A)if(a<t)s-=1n<<BigInt(Math.max(t-a-1,1));}return s}
function dp(n,A){
 const arc=(i,j)=>i===0?!A.includes(j):j===0?A.includes(i):i<j;
 const D=Array.from({length:1<<n},()=>Array(n).fill(0));
 for(let i=0;i<n;i++)D[1<<i][i]=1;
 for(let m=1;m<D.length;m++)for(let i=0;i<n;i++)if(D[m][i])for(let j=0;j<n;j++)
   if(!(m>>j&1)&&arc(i,j))D[m|1<<j][j]+=D[m][i];
 return BigInt(D.at(-1).reduce((x,y)=>x+y,0));
}
for(let k=4;k<=200;k++){
 const a=k>>1,b=k+1-a,A=[a,b,k+1],H=h(A);
 ok(H===(1n<<BigInt(k))-1n,'fan');
 for(let t=1;t<=k+1;t++){
  const B=A.includes(t)?A.filter(x=>x!==t):[...A,t], z=h(B)-H;
  if(k<=9)ok(h(B)===dp(k+2,B),'physical count');
  ok((z===2n||z===-2n)===(k===4&&t===4||k===6&&t===4),'only two spokes');
 }
}
for(const n of [3,7,21,63])ok(!Array.from({length:n},(_,x)=>x).some(x=>(x*x-x-1)%n===0),'no scalar root');
for(const n of [3,7,21,63]){
 let a=1,b=0,k=0;
 do{[a,b]=[b,(a+b)%n];k++;}while(a!==1||b!==0);
 ok(k===(n===3?8:n===63?48:16),'golden clock');
}
console.log('Exact path DP, fan-spoke cutoff, and scalar/ring CRT checks passed.');
