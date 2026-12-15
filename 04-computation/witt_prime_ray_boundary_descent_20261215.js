const primes=Array.from({length:3999},(_,i)=>i+2).filter(n=>{for(let d=2;d*d<=n;d++)if(n%d===0)return false;return true});
const e=q=>q===3?3:2;
const hidden=n=>primes.every(q=>q**e(q)>n||n%q**e(q)!==0);
const getVal=(n,q)=>{let k=0;while(n%q===0){n/=q;k++}return [n,k]};
const mod=(x,m)=>(x%m+m)%m;
const inv=(a,m)=>{for(let x=0;x<m;x++)if(mod(a*x,m)===1)return x;throw Error("inverse")};
const crt=(pq)=>{let x=0,m=1;for(const [p,r] of pq){x+=m*mod((r-x)*inv(m%p,p),p);m*=p;}return x};
const chosen=new Map([[1,-1],[6,-3],[18,5]]);
const G=[null];let comparisons=0,boundaries=0,forced=0;
const val=(n,q,m)=>{let a=G[n];if(typeof a==="number")return mod(a,m);if(n%q===0){const [u,k]=getVal(n,q);return val(n/q,q,q**k)}return q===2?0:mod(a.h*inv(2,m),m)};
for(let n=1;n<=4000;n++){
 const c=primes.filter(q=>n%q===0).map(q=>[q**getVal(n,q)[1],val(n/q,q,q**getVal(n,q)[1])]);
 G[n]=hidden(n)&&chosen.has(n)?{h:chosen.get(n)}:crt(c);
 if(typeof G[n]==="number"&&(G[n]>=n||G[n]<0))throw Error("height");
 for(const q of primes)if(n%q===0){const power=q**getVal(n,q)[1];if(val(n,q,power)!==val(n/q,q,power))throw Error("ghost");comparisons++}
}
for(let n=1;n<=4000;n++)if(hidden(n))for(const q of primes){
 const [u,k]=getVal(n,q),m=u*q**e(q);if(m>4000)continue;const a=q**(k+1);
 if(val(n,q,a)!==G[m]%a)throw Error("boundary");
 boundaries++;
 if(chosen.has(n)&&q!==2&&n%q!==0){if(mod(2*G[m]-chosen.get(n),q)!==0)throw Error("forced");forced++;}
}

console.log({comparisons,boundaries,forced});
