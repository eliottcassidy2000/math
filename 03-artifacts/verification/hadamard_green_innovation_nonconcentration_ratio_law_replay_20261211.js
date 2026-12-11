const assert=require('node:assert/strict');
const limit=160,mu=Array(limit+1).fill(1),uf=Array(limit+1).fill(1),marked=Array(limit+1).fill(false);
for(let p=2;p<=limit;p++)if(!marked[p]){
 for(let n=p;n<=limit;n+=p){marked[n]=true;mu[n]*=-1;}
 for(let n=p*p;n<=limit;n+=p*p)mu[n]=0;
 for(let j=p;j<=limit;j*=p)for(let n=j;n<=limit;n+=j)if(p%3===2)uf[n]*=-1;
}
const gcd=(a,b)=>b?gcd(b,a%b):a;
let count=0,max=0;
for(const a of [.6,1,2])for(const Y of [3,9,20,50])for(const N of [50,80,120,160]){
 let lhs=0, rhs=0;
 for(let i=1;i<=Y;i++){
   let T=0;for(let n=i;n<=N;n++)T+=mu[n]*uf[n]*n**(-a-.5);
   lhs+=(i**(2*a)-(i-1)**(2*a))*T*T;
 }
 for(let d=1;d<=N;d++)for(let e=1;e<=N;e++)if(gcd(d,e)===1&&mu[d]&&mu[e]){
   let z=0;
   for(let k=1;k*Math.max(d,e)<=N;k++)if(gcd(k,d*e)===1)
     z+=mu[k]**2*Math.min(Y,k*Math.min(d,e))**(2*a)/k**(2*a+1);
   rhs+=mu[d]*mu[e]*uf[d]*uf[e]*z/(d*e)**(a+.5);
 }
 max=Math.max(max,Math.abs(lhs-rhs));assert(Math.abs(lhs-rhs)<1e-9);count++;
}
console.log(count+' finite tail-to-ratio identities; max residual '+max);