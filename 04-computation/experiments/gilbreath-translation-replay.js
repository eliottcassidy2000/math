// Run: node gilbreath-translation-replay.js
const assert = require("node:assert/strict");
const row = a => a.slice(1).map((x,j) => Math.abs(x-a[j]));
const apex = a => {while(a.length>1) a=row(a);return a[0];};
function pascal(n) {
  const p=[[1n]];
  for(let i=1;i<=n;i++) p.push(Array.from({length:i+1},(_,j)=>(p[i-1][j-1]??0n)+(p[i-1][j]??0n)));
  return p;
}
function sourceApex(a,p,k) {
  const d=a.length-1, mod=1n<<BigInt(k);
  const sign=j=>j%2?-1n:1n;
  let total=a.reduce((v,x,j)=>v+sign(j)*p[d][j]*BigInt(x),0n),reads=0;
  for(let s=0;s<d;s++){
    const m=d-1-s;
    for(let j=0;j<=m;j++) {
      const c=2n*sign(j)*p[m][j];
      if(c%mod!==0n){total+=c*BigInt(Math.max(0,a[j+1]-a[j]));reads++;}
    }
    a=row(a);
  }
  return [Number((total%mod+mod)%mod),reads];
}
const p=pascal(128);
let checked=0;
for(let r=1;r<=7;r++) {
  const n=2**r;
  for(let trial=0;trial<8;trial++) {
    const a=Array.from({length:n+1},(_,j)=>(j*j*23+j*trial*17+trial*trial+5*j*j*j)%113);
    for(let k=2;k<=8;k++){
      const [z,reads]=sourceApex(a,p,k);
      assert.equal(z,apex(a)%(2**k));
      if(k===2) assert.equal(reads,3**r);
      if(k===3) assert.equal(reads,3**r+(r-1)*3**Math.max(0,r-2));
      checked++;
    }
  }
}
const primes=[];
for(let n=2;primes.length<1026;n++) if(!primes.some(q=>q*q<=n&&n%q===0)) primes.push(n);
let a=primes.slice(2).map((v,j)=>(v-primes[j+1])/2-1),u=a.slice(),v=a.slice(),firstMiss=-1,certs=0,depth=0;
while(a.length) {
  assert(a[0]<=u[0]); assert.equal(a[0],v[0]);
  if(u[0]<=1) certs++; else if(firstMiss<0) firstMiss=depth;
  u=u.slice(1).map((_,j)=>Math.max(u[j]-a[j+1]%2,u[j+1]-a[j]%2));
  v=v.slice(1).map((_,j)=>Math.max(v[j]-a[j+1],v[j+1]-a[j]));
  a=row(a);depth++;
}
assert.equal(certs,57);assert.equal(firstMiss,57);
console.log({carryChecks:checked,primeApexes:depth,parityCertificates:certs,firstMiss});

// Separate 2,048-apex test, keeping only low-digit sibling tolls.
for(let n=primes.at(-1)+1;primes.length<2050;n++)
  if(!primes.some(q=>q*q<=n&&n%q===0)) primes.push(n);
a=primes.slice(2).map((x,j)=>(x-primes[j+1])/2-1);
assert.equal(Math.max(...a),21);
assert.equal(a.filter(x=>x>=16).length,12);
const moduli=[2,4,8,16], count=[0,0,0,0], first=[-1,-1,-1,-1];
let bounds=moduli.map(()=>a.slice());
depth=0;
while(a.length) {
  bounds=bounds.map((u,k)=>{
    if(u[0]<=1) count[k]++;
    else if(first[k]<0) first[k]=depth;
    assert(a[0]<=u[0]);
    return u.slice(1).map((_,j)=>
      Math.max(u[j]-a[j+1]%moduli[k],u[j+1]-a[j]%moduli[k]));
  });
  a=row(a); depth++;
}
assert.deepEqual(count,[57,141,1510,2048]);
assert.deepEqual(first,[57,108,814,-1]);
console.log({moduli,count,first,depth});
