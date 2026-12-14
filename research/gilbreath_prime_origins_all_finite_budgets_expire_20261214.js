const N=18000, sieve=new Uint8Array(N+1), p=[];
for(let x=2;x<=N;x++)if(!sieve[x]){p.push(x);if(x*x<=N)for(let n=x*x;n<=N;n+=x)sieve[n]=1;}
let row=p.slice(1).map((x,i)=>x-p[i]);const J=10, caps=[0,2,4,8,16], limit=caps.at(-1)+1;
let d=Array.from({length:J},(_,j)=>Array.from({length:J},(_,i)=>i===j?0:limit));
const T=Array.from({length:J},()=>caps.map(()=>0));
for(let t=1;t<row.length;t++){
 d=d.map(old=>old.map((x,i)=>Math.min(limit,x+row[i+1],i+1<J?old[i+1]+row[i]:limit)));
 for(let j=0;j<J;j++)for(let k=0;k<caps.length;k++)if(!T[j][k]&&Math.min(...d[j])>caps[k])T[j][k]=t;
 if(T.every(row=>row.every(x=>x)))break;
 row=row.slice(1).map((x,i)=>Math.abs(row[i]-x));
}
const expected=[[1,3,4,6,16],[1,3,8,16,24],[1,2,8,16,24],[1,8,15,18,28],[1,1,2,8,24],[1,2,7,15,28],[1,1,2,8,24],[1,2,7,15,28],[1,2,8,24,36],[1,1,1,24,36]];
if(JSON.stringify(T)!==JSON.stringify(expected))throw Error("expiry replay");
console.log(T);
