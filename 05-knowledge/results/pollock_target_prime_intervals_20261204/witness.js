
"use strict";
const assert=require("node:assert/strict");
const mod=(a,m)=>(a%m+m)%m;
function pow(a,e,m){let v=1n;while(e){if(e&1n)v=v*a%m;e>>=1n;a=a*a%m;}return v;}
const gcd=(a,b)=>b?gcd(b,a%b):a<0n?-a:a;
const O=x=>x*(2n*x*x+1n)/3n;
const bank=[7,13,17,19,29,37,41,47,53,59,71,89,101,103,107,109,113,127,137,149,151,157,163,167,191,197,199,211,223,227,229,233,239,257,271,277,281,283,307,317,331,337,347,373,389,397,401,409,431,439,457,461,467,479,487,491,503,509,521,547,557];
let N=2n,W=5n;
for(const z of bank){
 const p=BigInt(z),regular=new Set();
 for(let x=0n;x<p;x++)if((6n*x*x+1n)%p)regular.add(O(x)%p);
 let a=0n;while(regular.has(a))a++;
 N+=W*mod((a-N)*pow(W%p,p-2n,p),p);
 W*=p;
}
assert.equal(N,473766018126924014931165321349182141192507249851278210186664537783623645628500317484521927853979605028670753727417046970288301614551682542n);
assert.equal(N%5n,2n);
const p=9292110159246398586881n,m=67608999665n,F=2n**37n;
assert.equal(p-1n,m*F);
assert(F*F>p && pow(3n,p-1n,p)===1n);
assert.equal(gcd(pow(3n,(p-1n)/2n,p)-1n,p),1n); // Pocklington, known factor 2^37.
const D=-4n*(2n+243n*N*N);
assert.equal(pow(mod(D,p),(p-1n)/2n,p),p-1n);
const T=2n*p*p;
assert.equal(T%5n,2n);
assert(88000n*T**3n < N && N < 92000n*T**3n);
const root=3930107753726778422544n;
const root2=59231077209508405274046738555478934920008341n;
assert.equal(root2%p,root);
assert.equal(mod(O(root2)-N,p*p),0n);
assert.notEqual((6n*root*root+1n)%p,0n);
const f=[19n,23n,31n],B=2n*f.reduce((s,x)=>s+O(x*T),0n);
const us=[2217813857498761677916573756349852777552712366n,1527067367806200630670965110655653147910247078n];
for(const [i,u] of us.entries()){
  const a=N-B-O(u),m=a/(4n*T),M=13547n*m;
  assert(a%(4n*T)===0n && 0n<u && u<=32n*T);
  assert(T*T<m && m<19n**3n*T*T);
  assert.equal(M%4n,BigInt(i+1));
  assert([1n,4n].includes(M%5n));
}
assert(100n**3n*88000n < 99n**3n*92000n);
assert(100n**3n*75000n < 99n**3n*78000n);
assert(8n*92000n < 2n**20n);
assert(125n**2n*980n**4n<2n**60n);
assert(164n**8n > 40320n*10000n*1000n**2n);
console.log("Certified an exact scale and two ports for a target that misses the entire old bank.");
console.log("N =",String(N),"p =",String(p),"T =",String(T));
