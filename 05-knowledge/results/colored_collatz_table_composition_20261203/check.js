"use strict";
const assert=require("node:assert/strict");
const gcd=(a,b)=>b?gcd(b,a%b):Math.abs(a);
const mod=(x,m)=>(x%m+m)%m;
function graph(m,e) {
 const E=x=>mod((m+1)/2*x,m), O=x=>E(3*x+e);
 const f=Array.from({length:m},(_,i)=>[E(i),O(i)]), rev=f.map(()=>[]);
 for(let i=0;i<m;i++)for(const j of f[i])rev[j].push(i);
 function reach(G,x){const ans=new Set([x]), todo=[x];
  for(let i=0;i<todo.length;i++)for(const y of G[todo[i]])if(!ans.has(y)){ans.add(y);todo.push(y);}
  return ans;
 }
 const a=reach(f,1),b=reach(rev,1), s=[...a].filter(x=>b.has(x));
 assert.equal(s.length,m%3?m:2*m/3);
 if(m%3===0){
  for(let x=0;x<m;x++){assert.ok(O(x)%3!==0);assert.equal(E(x)%3===0,x%3===0);}
  for(const x of s)assert.ok(x%3!==0);
 }
 const seam=f.map((row,i)=>row[0]===row[1]?i:-1).filter(x=>x>=0);
 assert.deepEqual(seam,[e===1?(m-1)/2:(m+1)/2]);
}
for(let m=3;m<=501;m+=2)for(const e of [1,-1])graph(m,e);
const ord=m=>{let a=2%m,r=1;while(a!==1){a=2*a%m;r++;}return r};
assert.deepEqual([7,21,63,189,17,51].map(ord),[3,6,6,18,8,8]);
assert.deepEqual(Array.from({length:31},(_,i)=>2*i+3).filter(m=>ord(m)===6),[9,21,63]);
for(let m=3;m<=61;m+=2){
 for(const e of [1,-1]){
  for(let len=1;len<=5;len++){
   const fs=[];
   for(let word=0;word<2**len;word++){
    let A=1,B=0;
    for(let j=0;j<len;j++)if(word>>j&1){A*=3;B=3*B+e*2**j;}
    fs.push([A,B]);
   }
   for(const [a,b] of fs)for(const [c,d] of fs){
    let C=0,g=gcd(a-c,m);
    for(let x=0;x<m;x++)if(((a-c)*x+b-d)%m===0)C++;
    assert.equal(C,(b-d)%g===0?g:0);
   }
  }
 }
}
for(let n=3;n<=8;n++){
 const shell=[];
 for(let i=0;i<n+2;i++)for(let j=i+2;j<n+2;j++)if(i===0||j===n+1)shell.push([i,j]);
 assert.equal(shell.length,2*n-1);
 let fixed=0; const used=new Set;
 for(const [i,j] of shell)used.add([i,j].toString() < [n+1-j,n+1-i].toString()?[i,j].toString():[n+1-j,n+1-i].toString());
 for(let t=0;t<2**shell.length;t++){
  if(shell.every(([i,j],a)=>{
   const b=shell.findIndex(([k,l])=>k===n+1-j&&l===n+1-i);
   return ((t>>a)^(t>>b))%2===0;
  }))fixed++;
 }
 assert.equal(used.size,n);assert.equal(fixed,2**n);
}
const prime=n=>n>=2&&!Array.from({length:Math.floor(Math.sqrt(n))-1},(_,k)=>k+2).some(k=>n%k===0);
for(const [e,start] of [[1,1],[-1,1],[-1,5],[-1,17]]){
 let n=start,w="";do{w+=prime(4*n+e)?"B":"K";n=n%2?3*n+e:n/2;}while(n!==start);
 console.log({e,start,w});
}
console.log("SCC, affine collision, shell, and order checks passed");
