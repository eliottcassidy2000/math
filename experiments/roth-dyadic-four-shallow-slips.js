const assert=require('node:assert/strict');
const mod=(a,m)=>((a%m)+m)%m;
function v(n){if(!n)return Infinity;let t=0;while(n%2n===0n){n/=2n;t++}return t;}
function prod(xs){const a=Array(xs.length+1).fill(0n);a[0]=1n;for(const x of xs)for(let j=xs.length;j>0;j--)a[j]+=x*a[j-1];return a;}
function build(m,vs,e) {
  const S=vs.reduce((a,b)=>a+b,0n), Z=-BigInt(m)/2n-S;
  const T=mod(S,2n)===BigInt((m/4)%2);
  const delta=m%8===4?1:(S%4n===0n?3:2);
  const z=Array(m).fill(0n);z[0]=Z;
  if(T){
    const W=-BigInt(m)/4n-Z-vs.reduce((a,b)=>a+b*b,0n);
    assert.equal(mod(W,2n),mod(Z,2n));
    const C=Number(mod(W,4n))||4;
    z.fill(1n,0,C);z[0]+=Z-BigInt(C);
    const j=C;
    const F=h=>z.reduce((a,b,i)=>a+(b+(i===0?2n*h:i===j?-2n*h:0n))**2n,0n)-W;
    let q=4n,h=0n;
    assert.equal(mod(F(h),q),0n);
    for(let i=2;i<e+delta-2;i++,q*=2n)if(mod(F(h),2n*q))h+=q/4n;
    assert.equal(mod(F(h),q),0n);z[0]+=2n*h;z[j]-=2n*h;
  }
  return {xs:[...z.map(a=>1n+2n*a),...vs.map(a=>2n*a)],T,delta};
}
let count=0,tested=0;
for(const m of [4,8,12,16,20,24])for(let e=1;e<=6;e++)for(let i=-8;i<9;i++)for(const vs of [[BigInt(i)],[BigInt(i),-3n],[BigInt(i),1n,-4n]]){
  if(vs.every(x=>x===0n))continue;
  const {xs,T,delta}=build(m,vs,e);
  const S=vs.reduce((a,b)=>a+b,0n), live=T&&delta===3?3*e+3:T?3*e+delta:2*e+2;
  const es=prod(xs); assert.equal(es[1],0n);
  const actual=Math.min(...es.slice(1).map((c,i)=>(i+1)*e+v(BigInt(1+i))+v(c)));
  const record=[m,e,vs.map(String),actual,live,es.slice(0,6).map(String)];
  const bit=(m%8===0&&S%4n===0n)?mod(S/4n+BigInt(m)/8n+vs.reduce((a,b)=>a+b*b,0n)/2n,2n):0n;
  if(T&&delta===3&&bit===0n)assert(actual>=live,record);else assert.equal(actual,live,record);
  count++;
  if(m===4)for(let n=0;n<128;n++){
    const ys=xs.map((x,i)=>i<m?x+2n*BigInt(((n+1)*((i+3)*(n+7)))%17):x);
    const E=prod(ys), actual=Math.min(...E.slice(1).map((c,i)=>(i+1)*e+v(BigInt(1+i))+v(c)));
    assert(actual<=live,[...record,n,actual]);tested++;
  }
}
console.log({count,tested});