// Synthetic exact decoder replay, not a prime check or RH evidence.
const assert=require('node:assert/strict');
const abs=x=>x<0n?-x:x;
function gcd(a,b){while(b)[a,b]=[b,a%b];return abs(a)}
function Q(a,b=1n){if(b<0n){a=-a;b=-b}const g=gcd(a,b);return [a/g,b/g]}
const add=([a,b],[c,d])=>Q(a*d+b*c,b*d), mul=([a,b],[c,d])=>Q(a*c,b*d);
const sub=(a,[b,c])=>add(a,[-b,c]);
const mag=([a,b])=>[abs(a),b], le=([a,b],[c,d])=>a*d<=b*c;
for(const [k,m] of [[4,1],[6,2],[8,3],[10,4]]){
  const L=64, lag=[1,...Array.from({length:m},(_,j)=>L*(j+1))], n0=100*L*m, y=new Map();
  const X=n=>BigInt(n)**BigInt(k);
  const H=n=>add(Q(123n*X(n)+X(n)**BigInt(m),X(n)**BigInt(m)),Q(n%2?1n:-1n,16n));
  for(let n=n0-m*L;n<n0;n++)y.set(n,H(n));
  let bits='';
  for(let n=n0;n<n0+32;n++){
    const x=X(n), xs=lag.map(d=>X(n-d));
    const c=xs.map((v,i)=>xs.reduce((a,w,j)=>i===j?a:mul(a,Q(x-w,v-w)),Q(v**BigInt(m),x**BigInt(m))));
    assert(le(c.reduce((a,b)=>add(a,mag(b)),Q(0n)),Q(7n,4n)));
    const p=c.reduce((a,v,i)=>add(a,mul(v,y.get(n-lag[i]))),Q(0n));
    const positive=sub(H(n),p)[0]>=0n;
    y.set(n,add(p,Q(positive?1n:-1n)));
    assert(le(mag(sub(y.get(n),H(n))),Q(1n)));
    bits+=positive?'1':'0';
  }
  console.log(k,m,bits);
}
