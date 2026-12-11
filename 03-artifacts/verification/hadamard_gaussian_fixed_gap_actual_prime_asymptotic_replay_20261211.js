const assert=require('node:assert/strict');
const max=32768,prime=Array(max+1).fill(true);prime[0]=prime[1]=false;
for(let p=2;p*p<=max;p++)if(prime[p])for(let j=p*p;j<=max;j+=p)prime[j]=false;
function lucas(n,k,p){while(k){if(k%p>n%p)return false;k=Math.floor(k/p);n=Math.floor(n/p);}return true;}
let checked=0;
for(const L of [2,4,8,16])for(let Q=8;L*Q<=max;Q*=2){
 const M=L*Q,fromBins=[],fromRails=[];
 for(let p=Math.floor(Math.sqrt(M))+1;p<M;p++)if(prime[p]){
   if(!Array.from({length:L-1},(_,i)=>(i+1)*Q).some(k=>lucas(M,k,p)))fromBins.push(p);
   checked++;
 }
 for(let a=1;a<Math.sqrt(M);a+=2){
   let v=1;while((L*v-1)%a)v++;
   for(let c=1;c*v<=Q-a;c+=2)if((M-c)%a===0){
     const p=(M-c)/a;if(p>Math.sqrt(M)&&prime[p])fromRails.push(p);
   }
 }
 assert.equal(new Set(fromRails).size,fromRails.length);
 assert.deepEqual(fromBins,fromRails.sort((a,b)=>a-b));
}
console.log(checked+' prime tests comparing Lucas directly with the interval compiler.');