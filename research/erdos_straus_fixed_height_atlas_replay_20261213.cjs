const assert=require("node:assert/strict");
const gcd=(a,b)=>b?gcd(b,a%b):a;
const X=100000,U=8,N=X+4*U*U;
const spf=new Uint32Array(N+1);
for(let i=2;i<=N;i++) if(!spf[i]){spf[i]=i;if(i*i<=N)for(let j=i*i;j<=N;j+=i)if(!spf[j])spf[j]=i}
const found=new Array(U+1).fill(0), firstMiss=new Array(U+1).fill(null);
let total=0;
for(let p=U+1;p<=X;p++) if(spf[p]===p){total++;
 let chosen=0;
 for(let u=1;u<=U&&!chosen;u++) for(let m=p+4*u*u;m>1;){
  const q=spf[m];while(m%q===0)m/=q;
  if((q+p)%(4*u))continue;
  const v=(p+q)/(4*u),h=(u+v)/q;
  if(gcd(u,v)!==1)continue;
  assert.ok(Number.isInteger(h)&&h>0);
  const P=BigInt(p),a=BigInt(u*v),b=P*BigInt(h*u),c=P*BigInt(h*v);
  assert.equal(4n*a*b*c,P*(a*b+b*c+c*a));
  chosen=u; break;
 }
 for(let u=1;u<=U;u++) if(chosen&&chosen<=u) found[u]++;else if(firstMiss[u]===null)firstMiss[u]=p;
}
console.log({total,found:found.slice(1),firstMiss:firstMiss.slice(1)});
