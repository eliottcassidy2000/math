'use strict';
const assert=require('node:assert/strict');
const way=(S,N)=>{
 const d=Array(N+1).fill(0);
 for(const s of S)for(let n=Math.floor(s/2)+1;n<Math.min(s,N+1);n++)d[n]++;
 return d;
};
const range=n=>Array.from({length:n},(_,i)=>i);
const N=4096;
const L=range(14).map(j=>2+2**(j+1)),R=range(14).map(j=>2+3*2**j);
assert.deepEqual(way(L,N),way(R,N));
const C=new Set(range(100).map(x=>x*x).filter(x=>x>=3));
const d=way(C,159),f=new Map([[3,d[2]]]);
for(let n=3;n<=159;n++){
 f.set(2*n-2,+C.has(2*n-2));
 f.set(2*n-1,d[n]-d[n-1]+f.get(n)-f.get(2*n-2));
}
for(const [j,b] of f)assert(b===+C.has(j));
console.log('4096 equal arrival counts for distinct sequences; square decoder through sum 317.');
const I=[6,28,496,8128];
for(let n=1;n<=8128;n++){
 const e=I.filter(s=>n<s&&s<2*n).map(s=>s-n);
 const p=I.filter(s=>s%n===0&&s/n<n).map(s=>s/n);
 assert(e.length<=1&&p.length<=1);
 for(const x of p) assert((x&(x-1))===0&&(n&(n-1))!==0);
}
console.log('Even-perfect sum and product checks through order 8128.');
const SL=new Set(range(8).map(j=>2**(j+1))),SR=new Set(range(8).map(j=>3*2**j));
for(let n=1;n<=129;n++){
 const z=U=>range(n).filter(i=>U.has(i+n)).length;
 assert(z(SL)===z(SR));
}
console.log('Product arrival collision checked on power-of-two exponent labels up to 129.');
for(let n=2;n<=64;n++){
 const deg=S=>range(n).map(i=>range(n).filter(j=>i!==j&&S.includes(i+j+2)).length).sort((a,b)=>a-b);
 if(deg(L).join(',')!==deg(R).join(',')){
  console.log('First different unordered degree lists:',n,deg(L),deg(R));break;
 }
}
