const assert=require('node:assert/strict');
const mod=(x,n)=>((x%n)+n)%n;
const primes=[];for(let n=2;n<=512;n++)if(!primes.some(p=>n%p===0))primes.push(n);
function powers(n){const r=[];for(const p of primes)if(n%p===0){let x=n,d=1;while(x%p===0){x/=p;d*=p;}r.push([p,d]);}return r;}
const G=Array(513).fill(0);
for(let n=2;n<G.length;n++){
 if(primes.includes(n)){G[n]=(n-1)>>1;continue;}
 const A=powers(n);
 G[n]=Array.from({length:n},(_,x)=>x).find(x=>A.every(([p,d])=>mod(x-G[n/p],d)===0));
 assert(G[n]!==undefined);
}
let tests=0;
for(const p of primes.filter(p=>p<=19)){
 const kmax=Math.floor(512/p),b=Array(kmax+1).fill(0);
 for(let k=1;k<=kmax;k++){
   let y=G[p*k];for(let d=1;d<k;d++)if(k%d===0)y-=d*b[d];
   assert.equal(y%k===0,true);b[k]=y/k;
   if(k%p===0)assert.equal(b[k]%p,0);
   tests++;
 }
}
for(const S of [[3,5],[3,5,7],[5,7,11]]){
 const P=S.reduce((a,b)=>a*b,1),m=(P-1)/2,F=[0,m];
 for(let n=2;n<=160;n++){
   if(S.some(p=>n%p===0))F[n]=G[n];
   else{
     const A=[...powers(n).map(([q,k])=>[k,F[n/q]]),...S.filter(p=>p*n<=512).map(p=>[p,G[p*n]])];
     let len=A.reduce((a,[d])=>a*d,1);
     F[n]=Array.from({length:len},(_,x)=>x).find(x=>A.every(([d,y])=>mod(x-y,d)===0));
     assert(F[n]!==undefined);
   }
   for(const [p,d] of powers(n))assert.equal(mod(F[n]-F[n/p],d),0);
 }
 assert(S.every(p=>mod(m,p)===G[p]));
}
console.log({tests,maxGhostIndex:512});
