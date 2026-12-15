const assert=require('node:assert/strict');
const mod=(a,n)=>((a%n)+n)%n;
function fac(n){const f=[];for(let p=2;p*p<=n;p++)if(n%p===0){let e=0;while(n%p===0){n/=p;e++;}f.push([p,e]);}if(n>1)f.push([n,1]);return f;}
const gcd=(x,y)=>y?gcd(y,x%y):x;
const phi=n=>fac(n).reduce((a,[p])=>a/p*(p-1),n);
function target(n,c){
 let u=0;for(let d=1;d<=gcd(c,n);d++)if(n%d===0&&c%d===0)u+=d*phi(n/d);
 return u;
}
let wedge=0,tile=0,gate=0,fields=0;
for(let n=3;n<=151;n+=2){
 const H=(n-1)/2,counts=Array(H+1).fill(0),square=Array(H+1).fill(0);
 for(let a=1;a<=H;a++){
   const d=gcd(a,n);assert.equal(Array.from({length:H},(_,i)=>i+1).filter(b=>a*b%n===0).length,(d-1)/2);
   const s=a*a%n;square[Math.min(s,n-s)]+=2;
   for(let b=a;b<=H;b++){const t=a*b%n;counts[Math.min(t,n-t)]++;}
 }
 assert.equal(counts[0],(target(n,0)-2*n+1+2*square[0])/8);
 for(let c=1;c<=H;c++){assert.equal(counts[c],(target(n,c)+square[c])/4);++wedge;}
 for(let B=1;B<=H;B++){
   const divisor=fac(n).some(([p])=>p<n&&p<=B);
   let zero=false;for(let a=1;a<=B;a++)for(let b=a;b<=H;b++)if((1+a*b)%n===1)zero=true;
   assert.equal(zero,divisor);tile++;
 }
}
function plus(x,y,z){return (z*x+1)*(z*y+1)===z*z*(x*y+1)+1;}
for(let x=1;x<=12;x++)for(let y=1;y<=12;y++)for(let z=1;z<=25;z++){
 assert.equal(plus(x,y,z),x+y===z);gate++;
}
for(const x of [1,2])for(const y of [1,2])for(const z of [1,2]){
 assert.equal(x*y+2===z+x+y,z===1+((x-1)&(y-1)));
}
for(let n=3;n<=135;n+=2){
 const fs=fac(n);
 for(let j=1;j<=4;j++){
   // Compare the recovered grouped-product polynomial at k=2j.
   const a=fs.reduce((v,[p,e])=>v*(BigInt(p)**BigInt(2*j*e)+BigInt(2*j*e*(p-1))*BigInt(p)**BigInt(2*j*e-1)),1n);
   const rhs=fs.reduce((v,[p,e])=>v*(BigInt(p)**BigInt(2*j*e-1))*BigInt(p+2*j*e*(p-1)),1n);
   assert.equal(a,rhs);fields++;
 }
}
console.log({wedge,tile,gate,fields});
