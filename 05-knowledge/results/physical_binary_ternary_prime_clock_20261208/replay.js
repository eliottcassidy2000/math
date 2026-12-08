'use strict';
const assert=require('node:assert/strict');
function adjacency(n,mask){const a=Array.from({length:n},()=>Array(n).fill(false));for(let j=1,k=0;j<n;j++)for(let i=0;i<j;i++,k++)if(mask>>k&1)a[i][j]=true;else a[j][i]=true;return a;}
function profile(a){const n=a.length,N=1<<n,end=Array.from({length:N},()=>Array(n).fill(0)),h=Array(N).fill(0);h[0]=1;
for(let s=1;s<N;s++)for(let j=0;j<n;j++)if(s>>j&1){const t=s^(1<<j);let v=t===0?1:0;for(let i=0;i<n;i++)if((t>>i&1)&&a[i][j])v+=end[t][i];h[s]+=v;end[s][j]=v;}
return [h[N-1],h.reduce((v,x,s)=>v+x*h[N-1-s],0)];}
const a=adjacency(7,1716652),b=adjacency(7,1716524);
assert.equal(1716652^1716524,128);
assert.deepEqual(profile(a),[73,1088]);assert.deepEqual(profile(b),[73,1028]);
assert.deepEqual(profile(adjacency(6,1154)),[31,328]);assert.deepEqual(profile(adjacency(7,422960)),[31,596]);
function wrap(a){const n=a.length;return Array.from({length:n+2},(_,i)=>Array.from({length:n+2},(_,j)=>i>0&&j>0&&i<=n&&j<=n?a[i-1][j-1]:(i===0&&j>0&&j<=n)||(i>0&&i<=n&&j===n+1)||(i===n+1&&j===0)));}
assert.equal(profile(wrap(a))[0],1161);assert.equal(profile(wrap(b))[0],1101);
const L=17n,m=703n;const mod=x=>x%m;
const seen=new Set();
for(let b=0n;b<18n;b++)for(let a=0n;a<36n;a++)seen.add(String(mod(2n**a*1088n**(L-b)*1028n**b)));
assert.equal(seen.size,648);
console.log('Physical arc switch, short wrap, and complete 648-address bank verified.');
