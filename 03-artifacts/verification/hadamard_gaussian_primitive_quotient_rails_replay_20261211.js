const A=require('node:assert/strict');
const sieve=Array(1<<17).fill(true);sieve[0]=sieve[1]=false;
for(let p=2;p*p<sieve.length;p++)if(sieve[p])for(let i=p*p;i<sieve.length;i+=p)sieve[i]=false;
const rails=[[3,5],[3,7],[3,13],[5,3],[5,11],[7,9],[9,7],[11,5],[13,3]];
let checks=0;
for(let b=10;b<=17;b++){
 const M=2**b, seen=[];
 for(let p=Math.floor(Math.sqrt(M))+1;p<M;p++)if(sieve[p]){
   const test=(k)=>Math.floor(k/p)<=Math.floor(M/p)&&k%p<=M%p;
   // Directly enumerate the digit rectangle's proper nonzero corners.
   const a=Math.floor(M/p),c=M%p;
   let survives=true;
   if(a>=16||c>=16)survives=false;
   else for(let y=0;y<=a;y++)for(let x=0;x<=c;x++){
     const k=y*p+x;
     if(k>0&&k<M&&k%16===0&&test(k))survives=false;
   }
   if(survives)seen.push(p);
   checks++;
 }
 const expected=[...Array.from({length:8},(_,i)=>M-2*i-1),...rails.map(([a,c])=>(M-c)/a)]
   .filter(p=>Number.isInteger(p)&&p>Math.sqrt(M)&&sieve[p]).sort((a,b)=>a-b);
 A.deepEqual(seen,expected);
}
console.log(checks+' exact large-prime checks across eight ranks.');