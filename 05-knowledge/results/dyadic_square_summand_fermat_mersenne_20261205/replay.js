// node replay.js
const assert=require('node:assert/strict');

function factor(n){
 const out=[];
 for(let d=2n;d*d<=n;d++)while(n%d===0n){out.push(d);n/=d}
 if(n>1n)out.push(n);
 return out;
}
function pow(a,m,p){
 let r=1n%p;for(;m;m>>=1n,a=a*a%p)if(m&1n)r=r*a%p;return r;
}
function gcd(a,b){return b?gcd(b,a%b):a}
const rows=[];
for(let r=1n;r<=12n;r++){
 const d=1n<<r,t=d*d-1n,X=d*d,H=X+1n,C=(t*t+1n)/2n,Cplus=(H*H+1n)/2n,k=4n*r-1n;
 assert.equal(C*Cplus,(1n<<(2n*k))+1n);
 assert.equal(gcd(C,Cplus),1n);
 assert.equal(gcd(H,C),r%2n?5n:1n);
 assert.equal(t*t+(C-1n)**2n,C*C);
 assert.equal(t*t+(2n*d)**2n,H*H);
 let f=factor(t),u=1n<<BigInt(new Set(f).size-1);
 if(r===1n)assert.equal(u,1n);
 else if(r<=3n)assert.equal(u,2n);
 else assert(u>=4n);
 if([1n,2n,3n,4n,8n].includes(r)){
  const q=factor(C);for(const p of q)assert.equal(pow(2n,2n*k,p),p-1n);
  rows.push([r,factor(H),q]);
 }
}
assert.deepEqual(rows,[
 [1n,[5n],[5n]],
 [2n,[17n],[113n]],
 [3n,[5n,13n],[5n,397n]],
 [4n,[257n],[13n,41n,61n]],
 [8n,[65537n],[5581n,384773n]]
]);
console.log('Replayed the two triangle formulas and the displayed factor data.');
