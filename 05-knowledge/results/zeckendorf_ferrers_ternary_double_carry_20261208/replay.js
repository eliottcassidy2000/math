'use strict';
const assert=require('node:assert/strict');
function H(a){const n=a.length,N=1<<n,T=new Int32Array(n*N);for(let i=0;i<n;i++)T[(1<<i)*n+i]=1;for(let s=1;s<N;s++)for(let i=0;i<n;i++)if(T[s*n+i]){let r=a[i]&~s;while(r){let b=r&-r;r^=b;let j=31-Math.clz32(b);T[(s|b)*n+j]+=T[s*n+i];}}let h=0;for(let i=0;i<n;i++)h+=T[(N-1)*n+i];return h;}

const A=[102,252,248,241,225,192,128,1];assert.equal(H(A),63);
const B=A.slice();B[0]^=1<<4;B[4]^=1;assert.equal(H(B),61);
function zeck(x){const f=[0,1,1];while(f.at(-1)<x)f.push(f.at(-1)+f.at(-2));const u=[];for(let i=f.length-1;i>=2;i--)if(f[i]<=x){x-=f[i];u.push(i);}return u;}
assert.deepEqual([21,61,63,65].map(zeck),[[8],[10,5,2],[10,6],[10,6,3]]);
function orbit(v,s,M){const n=3**s,d=n/3,V=new Set();let [x,y]=v;
 for(let b=0;b<d;b++){let u=x,w=y;for(let a=0;a<d;a++){V.add(u+','+w);assert.equal((u-v[0])%3,0);assert.equal((w-v[1])%3,0);u=13*u%n;w=13*w%n;}
 [x,y]=[(M[0]*x+M[1]*y)%n,(M[2]*x+M[3]*y)%n];}
 return V.size;}
for(let s=1;s<=5;s++)for(const v of [[1,0],[0,1],[1,1],[1,2]]){
 assert.equal(orbit(v,s,[34,21,21,13]),9**(s-1));assert.equal(orbit(v,s,[67,42,42,25]),9**(s-1));}
assert.equal(67*25-42*42,-89);assert.equal(34*13-21*21,1);
function kernel(a,b,k){let x=0;for(let u=0;u<3**a;u++)for(let v=0;v<3**b;v++)if(u*3**k%3**a===0&&v*3**k%3**b===0)x++;return x;}
for(let a=0;a<=4;a++)for(let b=0;b<=a;b++)for(let k=0;k<=5;k++)assert.equal(kernel(a,b,k),3**(Math.min(k,a)+Math.min(k,b)));
console.log('Two-axis ternary lifts, kernel Ferrers strips and the 61/63 calculation passed.');
