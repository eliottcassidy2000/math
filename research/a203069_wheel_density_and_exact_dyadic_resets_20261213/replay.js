"use strict";
const gcd=(a,b)=>b?gcd(b,a%b):a;
function mod(a,b){return (a%b+b)%b}
function inv(a,m){let [r,s,u,v]=[a,m,1n,0n];while(s){const q=r/s;[r,s,u,v]=[s,r%s,v,u-q*v]}if(r!==1n)throw Error("inverse");return mod(u,m)}
let W=0;for(let x=0;x<105;x++)if([3,5,7].some(p=>x%p===0))W++;
if(W!==57)throw Error("wheel");
function reset(L,align,res){
 let M=1n;for(let j=3n;j<=BigInt(2*L+49);j+=2n)M=M*j/gcd(M,j);
 const A=BigInt(align), R=BigInt(res)-8n;
 let n=10n+M*mod((R-10n)*inv(M%A,A),A);
 if(n<=20n)n+=M*A;
 if(mod(n+8n,A)!==BigInt(res))throw Error("alignment");
 let base=2n*n-20n;
 for(let j=3n;j<=BigInt(2*L+49);j+=2n)if((base+j)%j||base+j<=j)throw Error("composite");
 return {L,align,res,modulus:(M*A).toString(),start:(n+8n).toString()};
}
console.log({wheelAccepted:W,wheelPeriod:105,example:reset(64,64,1)});
