import assert from 'node:assert/strict';
const gcd=(a,b)=>b?gcd(b,a%b):a<0n?-a:a;
function rat(a,b=1n){a=BigInt(a);b=BigInt(b);const g=gcd(a,b);return [a/g,b/g];}
const add=([a,b],[c,d])=>rat(a*d+b*c,b*d);
const mul=([a,b],[c,d])=>rat(a*c,b*d);
function* triples(h){for(let i=0;i<=h;i++)for(let j=0;j<=h-i;j++)yield [i,j,h-i-j];}
function bound(m){
 let S=rat(1);
 for(let h=1;h<=4;h++)for(const [n1,n2,n3] of triples(h)){
  const r=n1+2*n2+3*n3;let v=rat(1);
  [n1,n2,n3].forEach((n,j)=>{for(let i=1;i<=n;i++)v=mul(v,rat(1,2*(j+1)*i));});
  const a=rat(r-n1,2*(m-1)),A=r*(r-1)*(r-2),B=A*(r-3);
  const b=rat(2*A+B,2*(m-1)*(m-2)),fallback=rat(r*(r-1),m-1);
  const sum=add(a,b),U=sum[0]*fallback[1]<=fallback[0]*sum[1]?sum:fallback;
  const L=U[0]>=U[1]?rat(0):rat(U[0]-U[1],U[1]);
  S=add(S,mul(v,h%2?L:rat(m,m-r)));
 }
 return S;
}
const q=bound(35);
assert.ok(q[0]*2n<q[1]);
console.log({m:35,exact:q.map(String),decimal:Number(q[0])/Number(q[1])});