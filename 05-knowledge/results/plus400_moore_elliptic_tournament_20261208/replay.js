'use strict';
const assert=require('node:assert/strict');
function gs(){const G=Array.from({length:50},()=>new Set());const e=(x,y)=>{G[x].add(y);G[y].add(x);};for(let x=0;x<5;x++)for(let y=0;y<5;y++){e(5*x+y,5*x+(y+1)%5);e(25+5*x+y,25+5*x+(y+2)%5);for(let m=0;m<5;m++)e(5*x+y,25+5*m+((y-m*x)%5+5)%5);}return G;}
function canonical(G,v){const B=[...G[v]].map(u=>[...G[u]].filter(x=>x!==v));let best=0,n=0;function f(i,S){if(i===B.length){if(S.length>best){best=S.length;n=0;}if(S.length===best)n++;return;}if(S.length+B.length-i<best)return;f(i+1,S);for(const x of B[i])if(S.every(y=>!G[x].has(y)))f(i+1,[...S,x]);}f(0,[]);return [best,n];}
function shortcut(x){return x%2?(3*x+1)/2:x/2;}
function profile(a){const n=a.length,N=1<<n,h=new Int32Array(N),D=new Int32Array(N*n);h[0]=1;for(let s=1;s<N;s++)for(let j=0;j<n;j++)if(s>>j&1){const t=s^(1<<j);let v=t?0:1;for(let i=0;i<n;i++)if((t>>i&1)&&(a[i]>>j&1))v+=D[t*n+i];D[s*n+j]=v;h[s]+=v;}return [h[N-1],h.reduce((s,x,i)=>s+x*h[N-1-i],0)];}
function census(n,Q){const a=Array(n),F=[];for(let j=1;j<n;j++)for(let i=0;i<j;i++)if(j>i+1)F.push([i,j]);const S={};for(let m=0;m<1<<F.length;m++){a.fill(0);for(let i=0;i<n-1;i++)a[i]|=1<<(i+1);for(let i=0;i<F.length;i++){const [x,y]=F[i];if(m>>i&1)a[x]|=1<<y;else a[y]|=1<<x;}const [h,q]=profile(a);if(q===Q)S[h]=(S[h]||0)+1;}return S;}
assert.deepEqual(canonical(gs(),0),[7,6450]);
assert.deepEqual([1,2,3,4,5,6,7].map(n=>census(n,400)),[{},{},{},{},{},{},{11:33}]);
const T=[6,4,0,19,3]; // arcs defined below directly via three cyclic modules
const A=[0,0,0,0,0],B=[[0,1],[2,3],[4]];
A[0]|=1<<1;A[2]|=1<<3;
for(let i=0;i<3;i++)for(const x of B[i])for(const y of B[(i+1)%3])A[x]|=1<<y;
assert.deepEqual(profile(A),[11,100]);
const D=A.map(x=>x|(3<<5)).concat([1<<6,0]);assert.deepEqual(profile(D),[11,400]);
for(let n=1;n<=128;n++){let a=n,b=n+400,k=0;for(let i=0;i<4;i++){assert.equal(a%2,b%2);k+=a%2;a=shortcut(a);b=shortcut(b);}assert.equal(b-a,25*3**k);}
assert.equal(7**3+7**2+7+1,400);assert.equal(8*(7**2+1),400);assert.equal(2**4*5**2,400);
console.log('The 400 two-cover fiber, stress-core lift, HS local lines and four-parity carry verified.');
