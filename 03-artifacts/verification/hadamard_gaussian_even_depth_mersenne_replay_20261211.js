const assert=require('node:assert/strict');
const gcd=(a,b)=>b===0n?a:gcd(b,a%b);
const prime=n=>n>=2&&!Array.from({length:Math.max(0,Math.floor(Math.sqrt(n))-1)},(_,i)=>i+2).some(d=>n%d===0);
let checks=0;
for(let M=4;M<=512;M*=2){
 const evens=[];
 let c=1n;
 for(let k=1;k<M;k++){
   c=c*BigInt(M-k+1)/BigInt(k);
   if(k%2===0)evens.push([k,c]);
 }
 assert.equal(evens.reduce((g,[_,c])=>gcd(g,c),0n),prime(M-1)?2n*BigInt(M-1):2n);
 for(let p=3;p<M;p+=2)if(prime(p)){
   const obs=evens.find(([_,c])=>c%BigInt(p)!==0n)?.[0]??M;
   let u=2;
   if(M%p===1){
     let m=M-1,a=1;
     while(m%p===0){m/=p;a*=p;}
     u=1+a;
   }
   assert.equal(obs,u);
   checks++;
 }
}
console.log(checks+' exact odd-prime depth checks; eight complete gcds.');