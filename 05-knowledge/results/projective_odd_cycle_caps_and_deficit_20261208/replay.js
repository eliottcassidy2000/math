'use strict';
const assert=require('node:assert/strict');
const F=[];for(let i=1;i<=7;i++)for(let j=i+1;j<=7;j++){const k=i^j;if(j<k)F.push([i-1,j-1,k-1]);}
function profile(n,a){const N=1<<n,A=Array.from({length:N},()=>Array(n).fill(0));for(let j=0;j<n;j++)A[1<<j][j]=1;for(let s=1;s<N;s++)for(let i=0;i<n;i++)if(A[s][i])for(let j=0;j<n;j++)if(!(s>>j&1)&&(a[i]>>j&1))A[s|1<<j][j]+=A[s][i];return A[N-1].reduce((x,y)=>x+y,0);}
function census(){const out={},bins={};for(let m=0;m<1<<F.length;m++){const a=Array(7).fill(0);
for(let j=0;j<F.length;j++){const [x,y,z]=F[j];for(const [i,k] of [[x,y],[y,z],[z,x]])if(m>>j&1)a[i]|=1<<k;else a[k]|=1<<i;}
let c=0,d=0;for(let i=0;i<7;i++)for(let j=i+1;j<7;j++)for(let k=j+1;k<7;k++){
const ij=a[i]>>j&1,jk=a[j]>>k&1,ki=a[k]>>i&1;if(ij!==jk||jk!==ki)continue;c++;
const mask=(1<<i)|(1<<j)|(1<<k);d+=F.filter(L=>L.every(v=>!(mask>>v&1))).length;}
assert.equal(c,14);assert.equal(d,7);
const h=profile(7,a);out[h]=(out[h]||0)+1;const dual=[4,2,6,1,5,3,7],s=dual.reduce((v,a,i)=>m>>i&1?v^a:v,0);if(!bins[s])bins[s]=new Set();bins[s].add(h);}
return {out,bins:Object.fromEntries(Object.entries(bins).map(([k,v])=>[k,[...v]]))};}

const fin=census();
assert.deepEqual(fin.out,{171:112,189:16});
for(let s=0;s<8;s++)assert.deepEqual(fin.bins[s],[s===1?189:171]);
function completion(lines,k){
 const deg=new Map();for(const L of lines)for(const u of L)deg.set(u,1+(deg.get(u)||0));
 const D=[...deg].filter(([,r])=>r===k-1).map(([u])=>u).sort((a,b)=>a-b);
 assert.equal(D.length,k);assert(lines.every(L=>L.filter(u=>D.includes(u)).length===1));
 return D;
}
for(let i=0;i<F.length;i++)assert.deepEqual(completion(F.filter((_,j)=>j!==i),3),F[i]);
console.log('All 128 Fano orientations, the eight syndromes, and seven unique deficit-one repairs passed.');
