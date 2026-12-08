'use strict';
const assert=require('node:assert/strict');
function adjacency(n,mask){const a=Array(n).fill(0);for(let j=1,k=0;j<n;j++)for(let i=0;i<j;i++,k++)if(mask>>k&1)a[i]|=1<<j;else a[j]|=1<<i;return a;}
function profile(a){const n=a.length,N=1<<n,end=new Int32Array(N*n),h=new Int32Array(N);h[0]=1;
for(let s=1;s<N;s++)for(let j=0;j<n;j++)if(s>>j&1){const t=s^(1<<j);let v=t===0?1:0;for(let i=0;i<n;i++)if((t>>i&1)&&(a[i]>>j&1))v+=end[t*n+i];h[s]+=v;end[s*n+j]=v;}
let q=0;for(let s=0;s<N;s++)q+=h[s]*h[N-1-s];return [h[N-1],q];}
function scan7(){const n=7,free=[];let fixed=0;for(let j=1,k=0;j<n;j++)for(let i=0;i<j;i++,k++)if(j===i+1)fixed|=1<<k;else free.push(k);
const qs=new Set();for(let x=0;x<1<<free.length;x++){let m=fixed;for(let k=0;k<free.length;k++)if(x>>k&1)m|=1<<free[k];let [h,q]=profile(adjacency(n,m));if(h===25)qs.add(q);}
return [...qs].sort((a,b)=>a-b);}

function join(...parts){let out=[],k=0;for(const part of parts){const add=(1<<k)-1;for(let i=0;i<k;i++)out[i]|=((1<<part.length)-1)<<k;for(const row of part)out.push((row<<k)&~add);k+=part.length;}return out;}
const tt=adjacency(12,(1<<30)-1);
for(let i=0;i<12;i++)tt[i]=((1<<12)-1)^((1<<(i+1))-1);
tt[0]^=1<<11;tt[11]|=1;
assert.deepEqual(profile(tt),[1025,122192]);
const f=adjacency(4,8),g=adjacency(6,3136);
assert.deepEqual(profile(f),[5,32]);assert.deepEqual(profile(g),[41,416]);
assert.deepEqual(profile(join(f,f,g)),[1025,425984]);
assert.deepEqual(scan7(),[548,608]);
function logs(x,p){let y=1;for(let j=0;j<(p===27?18:p-1);j++){if(y===x%p)return j;y=y*2%p;}throw Error('nonunit');}
assert.deepEqual([122192,425984].map(q=>[19,37,27].map(p=>logs(q,p))),[[13,17,15],[2,26,5]]);
console.log('Equal-H carry, two-cover readouts, and seven-vertex exclusion verified.');
