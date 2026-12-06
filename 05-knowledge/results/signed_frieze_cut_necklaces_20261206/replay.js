'use strict';
const assert=require('node:assert/strict');
const r=n=>Array.from({length:n},(_,i)=>i);
const bits=(n,m)=>r(n).map(i=>(m>>i)&1);
const walls=b=>b.map((a,i)=>a^(i===b.length-1?1^b[0]:b[i+1]));
const key=b=>r(b.length).map(i=>b.slice(i).concat(b.slice(0,i)).join('')).sort()[0];
const cut=(i,j,b)=>i!==j&&((i<j)!==Boolean(b[i]^b[j]));
const gcd=(a,b)=>b?gcd(b,a%b):a;
function h(n,arc){
 const dp=r(1<<n).map(()=>r(n).map(()=>0));
 for(let i=0;i<n;i++)dp[1<<i][i]=1;
 for(let s=1;s<(1<<n);s++)for(let i=0;i<n;i++)if(dp[s][i])for(let j=0;j<n;j++)if(!(s>>j&1)&&arc(i,j))dp[s|(1<<j)][j]+=dp[s][i];
 return dp.at(-1).reduce((a,b)=>a+b);
}
function fr(n,k){
 const ix=r(n).sort((i,j)=>k*i%n-k*j%n),b=ix.map(i=>Math.floor(k*i/n)%2);
 assert(r(n).every(i=>r(n).every(j=>i===j||cut(i,j,b)=== (Math.sin(k*Math.PI*(ix[j]-ix[i])/n)>0))));
 const u=r(2*n).find(j=>j*k%(2*n)===1);
 assert.deepEqual(b,r(n).map(j=>Math.floor(u*j/n)%2));
 const w=walls(b),p=r(n).filter(i=>w[i]),gaps=p.map((i,j)=>(p[(j+1)%p.length]-i+n)%n||n);
 assert.equal(p.length,Math.min(u,2*n-u));
 assert(Math.max(...gaps)-Math.min(...gaps)<=1);
 return [b.join(''),key(w),h(n,(i,j)=>cut(i,j,b))];
}
for(const n of [5,7,9,11,13,15])for(let k=1;k<n;k+=2)if(gcd(k,n)===1)console.log('frieze',n,k,fr(n,k));
assert.deepEqual(fr(5,3),['01001','01011',11]);
assert.equal(key(walls(bits(5,4))),'01011');
assert.deepEqual([1,3,5].map(k=>fr(7,k)[2]),[1,123,137]);
assert.equal(key(walls(bits(7,10))),'0011111');
assert.equal(h(7,(i,j)=>cut(i,j,bits(7,10))),105);
const cy=[];const b=bits(7,10);
for(let v=0;v<7;v++){
 function f(p,S){if(p.length>=3&&p.length%2&&cut(p.at(-1),v,b))cy.push([S,p.length]);
 for(let j=v+1;j<7;j++)if(!(S>>j&1)&&cut(p.at(-1),j,b))f([...p,j],S|1<<j);}
 f([v],1<<v);
}
assert.deepEqual([3,5,7].map(k=>cy.filter(x=>x[1]===k).length),[11,21,8]);
assert.equal(cy.reduce((z,[p],i)=>z+cy.slice(i+1).filter(([q])=>!(p&q)).length,0),6);
const map=new Map();
for(let m=0;m<64;m++){
 const b=bits(7,m),k=key(walls(b));const a=h(7,(i,j)=>cut(i,j,b));
 if(map.has(k))assert.equal(a,map.get(k));else map.set(k,a);
}
assert.deepEqual([...map.values()].sort((a,b)=>a-b),[1,33,47,47,51,105,123,137,151,175]);
for(let m=1;m<=6;m++)assert.equal(h(2*m+1,(i,j)=>cut(i,j,bits(2*m+1,1<<m))),2+(2**m-1)**2);
let F=r(17).map(i=>+(i===1));
for(const s of [1,11])for(let j=s;j<F.length;j+=s){const f=[...F];for(let i=j;i<F.length;i++)F[i]=f[i]-2*f[i-j]+(f[i-2*j]||0);}
assert.deepEqual([2,3,4,8,11].map(i=>F[i]),[-2,-1,2,0,1]);
console.log('switching counts, cubed-frieze cuts, and eta coefficients checked');
