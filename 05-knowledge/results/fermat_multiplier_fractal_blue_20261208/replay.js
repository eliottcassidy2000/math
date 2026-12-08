'use strict';
const assert=require('node:assert/strict');
const mod=(a,n)=>(a%n+n)%n;
const gcd=(a,b)=>b?gcd(b,a%b):a;
function fixed(n,K){let used=new Set([0]),r=0;
 for(let a=1;a<n;a++){if(used.has(a))continue;const orb=new Set(K.map(k=>k*a%n));assert(!orb.has(mod(-a,n)));for(const u of orb){used.add(u);used.add(mod(-u,n));}r++;}return r;}
const cyc=(x,n)=>{let a=[1],y=x%n;while(y!==1){a.push(y);y=y*x%n;}return a;};
assert.equal(fixed(91,cyc(16,91)),15); // 16 = (2 mod 7, 3 mod 13)
const H=cyc(16,91).flatMap(()=>[]);for(let u=1;u<91;u++)if(cyc(2,7).includes(u%7)&&cyc(3,13).includes(u%13))H.push(u);
assert.equal(H.length,9);assert.equal(fixed(91,H),7);
const p=641n,q=6700417n,N=p*q,h1=5n,h2=52347n;
const r=((1n+(p-1n)/h1)*(1n+(q-1n)/h2)-1n)/2n;
const blue=(p-1n)*(q-1n)/(2n*h1*h2);
assert.equal(N,4294967297n);assert.equal(r,8320n);assert.equal(blue,8192n);
assert.equal(N*h1*h2,1124143265480295n);
assert.equal(r-14n,8306n);
function stabilizers(n){
 const yes=new Set();const U=Array.from({length:n-1},(_,i)=>i+1).filter(x=>gcd(x,n)===1);
 for(let m=0;m<1<<((n-1)/2);m++){
  const D=new Set();for(let j=1;j<=(n-1)/2;j++)D.add((m>>(j-1)&1)?j:n-j);
  let size=0;for(let u of U)if([...D].every(x=>D.has(u*x%n)))size++;yes.add(size);
 }
 return [...yes].sort((x,y)=>x-y);
}
assert.deepEqual(stabilizers(17),[1]);
assert.deepEqual(stabilizers(9),[1,3]);
assert.deepEqual(stabilizers(21),[1,3]);
console.log('Cyclic and CRT stabilizer tests passed; 8320 maximal bits, 8192 arithmetic blue paths up to isomorphism.');
