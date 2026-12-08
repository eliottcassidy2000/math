'use strict';
const assert=require('node:assert/strict');
const phi=(1+Math.sqrt(5))/2,alpha=1/phi**2;
const F=[0,1,1];while(F.at(-1)<100000)F.push(F.at(-1)+F.at(-2));
function u(n){for(let i=F.length-1;i>=3;i--)if(n>=F[i])n-=F[i];return n;}
let U=0,B=0;
for(let n=0;n<=40000;n++){
 assert.equal(U,Math.floor(alpha*(n+1)));
 assert.equal(u(n),Math.floor(alpha*(n+2))-Math.floor(alpha*(n+1)));
 if(n>=2){assert(u(n-1)+u(n-2)<2);B+=1-u(n-1)-u(n-2);assert.equal(B,n-1-Math.floor(alpha*(n+1))-Math.floor(alpha*n));}U+=u(n);
}
const mod=(a,p)=>(a%p+p)%p;
const inv=(x,p)=>{for(let y=1;y<p;y++)if(mod(x*y,p)===1)return y;throw Error('zero');};
for(let p=5;p<=101;p++){if(Array.from({length:Math.max(0,p-2)},(_,i)=>i+2).some(x=>p%x===0))continue;
 const t=mod(4*inv(3,p),p),ys=[t,inv(t,p),1-t,inv(1-t,p),t*inv(t-1,p),(t-1)*inv(t,p)].map(x=>mod(x,p));
 assert.equal(new Set(ys).size,p===5||p===7?3:p===13?2:6);
}
console.log('Ferrers fibre formulas and all exceptional primes in range verified.');
