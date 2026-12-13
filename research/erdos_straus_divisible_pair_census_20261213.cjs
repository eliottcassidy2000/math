const assert = require("node:assert/strict");
const X=Number(process.argv[2]??1_000_000_000);
assert.ok(Number.isInteger(X)&&X>=5&&X<=1_000_000_000);
const ps=new Uint8Array((X>>4)+1);
const prime=p=>!(ps[p>>4]&(1<<((p>>1)&7)));
for(let i=3;i*i<=X;i+=2)if(prime(i))
  for(let j=i*i;j<=X;j+=2*i)ps[j>>4]|=1<<((j>>1)&7);
function typeII(p){
  for(let v=1;3*v<=p+1;v++){
    const t=Math.ceil((p+1)/(4*v)), w=4*t*v-p;
    if((v+1)%w===0)return [v,t,w];
  }
  return null;
}
function typeI(p){
  for(let v=2;2*v<=3*p+1;v++){
    const h=v-p%v;
    if(3*h>v+1||(v+1)%h!==0)continue;
    const w=(v+1)/h, q=BigInt(p)*BigInt(w)+1n, k=4n*BigInt(v);
    if(q%k===0n)return [v,Number(q/k),w];
  }
  return null;
}
function check(p,[v,t,w],which){
  const P=BigInt(p),V=BigInt(v),T=BigInt(t),H=BigInt((v+1)/w);
  const [a,b,c]=which==="I"?[H*T,H*T*V,P*T*V]:[T*V,P*H*T,P*H*T*V];
  assert.equal(4n*a*b*c,P*(a*b+b*c+c*a));
  return [a,b,c].map(String);
}
let count=0, hitII=0;
const repairs=[], misses=[];
for(let p=5;p<=X;p+=4)if(prime(p)){
  const ans=typeII(p); count++;
  if(ans){hitII++; if(p<=10000)check(p,ans,"II");continue;}
  const repair=typeI(p);
  if(!repair){misses.push(p);continue;}
  repairs.push([p,repair,check(p,repair,"I")]);
}
console.log({X,count,hitII,repairs,misses});
