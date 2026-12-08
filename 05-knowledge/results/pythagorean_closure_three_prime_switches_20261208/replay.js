'use strict';
const assert=require('node:assert/strict');
function adjacency(n,mask){const a=Array.from({length:n},()=>Array(n).fill(false));for(let j=1,k=0;j<n;j++)for(let i=0;i<j;i++,k++)if(mask>>k&1)a[i][j]=true;else a[j][i]=true;return a;}
function profile(a){const n=a.length,N=1<<n,end=Array.from({length:N},()=>Array(n).fill(0)),h=Array(N).fill(0);h[0]=1;
for(let s=1;s<N;s++)for(let j=0;j<n;j++)if(s>>j&1){const t=s^(1<<j);let v=t===0?1:0;for(let i=0;i<n;i++)if((t>>i&1)&&a[i][j])v+=end[t][i];h[s]+=v;end[s][j]=v;}
return [h[N-1],h.reduce((v,x,s)=>v+x*h[N-1-s],0)];}
const a=1716652,b=1716524,c=191975,d=191971;
assert.equal(a^b,128);assert.equal(c^d,4);
assert.deepEqual([a,b,c,d].map(m=>profile(adjacency(7,m))),[[73,1088],[73,1028],[77,1108],[77,1048]]);
const mod=(x,m)=>((x%m)+m)%m;
function logs(x,p){let v=1;for(let k=0;k<(p===27?18:p-1);k++){if(v===x%p)return k;v=v*2%p;}throw Error('not a unit');}
assert.deepEqual([1088,1028,1108,1048].map(q=>[19,37,27].map(p=>logs(q,p))),[[16,13,3],[1,21,1],[14,19,0],[13,28,14]]);
assert.equal(mod(-215,18),1);
const M=19n*37n*27n,L=17n,seen=new Set();
for(let b=0n;b<18n;b++)for(let c=0n;c<18n;c++)for(let a=0n;a<36n;a++)seen.add(String(2n**a*1088n**(L-b)*1028n**b*1108n**(L-c)*1048n**c%M));
assert.equal(seen.size,11664);
const baselines=[];for(let j=17n;j<=18n;j++)for(let k=17n;k<=20n;k++)baselines.push(Number(73n**j*77n**k%M));
for(let n=0;n<Number(M);n++)assert(baselines.some(x=>[19,37,3].every(p=>(n-x)%p!==0)));
assert.equal(23*23+40*40,2129);
assert.equal(1161,27*43);
console.log('Two actual arc switches, 11,664 unique unit addresses, and all eight baseline choices verified.');
