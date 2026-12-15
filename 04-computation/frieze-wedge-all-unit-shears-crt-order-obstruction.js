// node 04-computation/frieze-wedge-all-unit-shears-crt-order-obstruction.js
const gcd=(a,b)=>b?gcd(b,a%b):Math.abs(a);
function wedge(x,y,n) {
  const fold=z=>Math.min(z,n-z);
  return [fold(x),fold(y)].sort((a,b)=>a-b).join(",");
}
let tested=0;
for(let n=3;n<=109;n+=2) for(let a=0;a<n;a++) {
  if(gcd(a,n)>1)continue;
  const bank=new Map();
  for(let x=0;x<n;x++)for(let y=0;y<n;y++) {
    if(x>n/2 || (!x && y>n/2))continue; // representatives modulo global sign
    const key=wedge(x,y,n)+"|"+wedge((x+a*y)%n,y,n);
    bank.set(key,1+(bank.get(key)||0));
  }
  const expected=(gcd(n,a*a+4)+gcd(n,a*a-4)-gcd(n,a-2)-gcd(n,a+2))/4;
  const doubletons=[...bank.values()].filter(x=>x>1);
  if(doubletons.length!==expected || doubletons.some(s=>s!==2))throw Error(n+","+a);
  tested++;
}
console.log(tested);
