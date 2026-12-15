
function gauss(n,r,q){if(r<0||r>n)return 0n;let a=1n,b=1n;for(let i=0;i<r;i++){a*=q**BigInt(n-i)-1n;b*=q**BigInt(r-i)-1n;}return a/b;}
function spectrum(q,b,r){
 let z={};const Q=q*q;for(let t=0;t<=Math.floor(r/2);t++){
  const d=r-2*t;if(d>b-t)continue;
  let a=gauss(b,t,Q),c=1n,w=1n;for(let i=0;i<d;i++){c*=Q**BigInt(b-t)-Q**BigInt(i);w*=q**BigInt(d)-q**BigInt(i);}
  z[d]=(z[d]??0n)+a*c/w;
 }
 let L=(q**BigInt(b)+1n)*gauss(b,r,q);if(L){z[r]-=L;z[0]=(z[0]??0n)+L;}
 return [z, Object.values(z).reduce((s,x)=>s+x,0n)];
}

function multiply(a,b){let x=0;while(b){if(b&1)x^=a;b>>=1;a<<=1;if(a&64)a^=67;}return x;}
function power(a,b){let t=1;for(let j=0;j<b;j++)t=multiply(t,a);return t;}
function fp(x){return Number(BigInt(x));}
const H=power(2,21),J=power(2,9);if(H===1||J===1||power(H,3)!==1||power(J,7)!==1)throw Error("subfield degrees");
function extend(A,x){if(A.includes(x))return A;return A.concat(A.map(a=>a^x));}
function hull(B,c,d){let U=[0];for(const x of B){let z=x;for(let j=0;j<d;j++){U=extend(U,z);z=multiply(z,c);}}return U;}
const assertions=require("node:assert/strict");
let all=new Map([["1",[0]]]),checked=0;
for(let r=1;r<=6;r++){
 const N=new Map; for(const A of all.values())for(let x=1;x<64;x++)if(!A.includes(x)){const U=extend(A,x),key=U.reduce((s,i)=>s|(1n<<BigInt(i)),0n).toString();if(!N.has(key))N.set(key,U);}
 all=N;
 const obs={};for(const B of N.values()){
  const A=hull(B,H,2),C=hull(B,J,3),d=Math.log2(A.filter(v=>C.includes(v)).length)-r;
  obs[d]=(obs[d]??0)+1;checked++;
 }
 const [expected,total]=spectrum(2n,3,r);assertions.equal(total,BigInt(N.size));
 for(const [i,n] of Object.entries(expected))assertions.equal(BigInt(obs[i]??0),n);
 console.log(r,obs);
}
console.log({checked});
