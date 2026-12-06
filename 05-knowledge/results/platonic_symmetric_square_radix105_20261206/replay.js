'use strict';
const assert=require('node:assert/strict');
const A=[2,-1,1,0],B=[2,1,1,0],C=[1,2,0,1],I=[1,0,0,1],G=[A,B,C];
const mul=(a,b)=>[a[0]*b[0]+a[1]*b[2],a[0]*b[1]+a[1]*b[3],a[2]*b[0]+a[3]*b[2],a[2]*b[1]+a[3]*b[3]];
const mod=(a,p)=>(a%p+p)%p;
function norm(m,p){const z=m.map(x=>mod(x,p)),u=z.find(x=>x!==0);let v=1;while(v*u%p!==1)v++;return z.map(x=>x*v%p);}
function group(p){
 const m=[I],index=new Map([[I.join(''),0]]),moves=G.map(()=>[]);
 for(let i=0;i<m.length;i++)G.forEach((g,k)=>{
  const t=norm(mul(g,m[i]),p),s=t.join('');
  if(!index.has(s)){index.set(s,m.length);m.push(t);}
  moves[k][i]=index.get(s);
 });
 return [m,moves];
}
const g3=group(3),g5=group(5),g7=group(7);
assert.deepEqual([g3[0].length,g5[0].length,g7[0].length],[24,60,336]);
const N=24*60*336, idx=(a,b,c)=>a+24*(b+60*c), next=G.map(()=>new Int32Array(N));
for(let c=0;c<336;c++)for(let b=0;b<60;b++)for(let a=0;a<24;a++)for(let k=0;k<3;k++)
 next[k][idx(a,b,c)]=idx(g3[1][k][a],g5[1][k][b],g7[1][k][c]);
let F=Int32Array.of(0);
const sizes=[1];
for(let d=1;d<=40;d++){
 const a=new Uint8Array(N),T=new Int32Array(N);let n=0;
 for(const x of F) for(const m of next){let y=m[x];if(!a[y]){a[y]=1;T[n++]=y;}}
 F=T.subarray(0,n);sizes.push(n); if(n===N/2)break;
}
console.log('frames',sizes);

assert.deepEqual(sizes,[1,3,9,27,81,243,729,2173,6421,18017,47645,109981,195596,238624,241809,241920]);
function ord(M,p,projective){
 let x=I,o=0;
 do{x=mul(M,x).map(y=>mod(y,p));o++;}
 while((projective?norm(x,p):x).join('')!==I.join(''));
 return o;
}
const Q=[0,1,1,1];
assert.deepEqual([3,5,7].map(p=>[ord(Q,p,false),ord(Q,p,true)]),[[8,4],[20,5],[16,8]]);
const D=n=>String(n).split('').reduce((s,d)=>s+Number(d)**3,0);
function orbit(n){const m=new Map();while(!m.has(n)){m.set(n,m.size);n=D(n);}return [Math.min(...[...m.keys()].slice(m.get(n))),[...m.keys()]];}
const cyc=new Set(),hist=[new Set(),new Set(),new Set()];
let basin407=0;
for(let n=1;n<=2916;n++){
 const [rep]=orbit(n);cyc.add(rep);hist[n%3].add(rep);
 if(rep===407)basin407++;
}
assert.deepEqual([...cyc].sort((a,b)=>a-b),[1,55,136,153,160,370,371,407,919]);
assert.deepEqual(hist.map(x=>x.size),[1,6,2]);
assert.equal(basin407,105);
assert.equal(D(46),280);assert.equal(D(64),280);
assert.deepEqual([orbit(11*46)[0],orbit(11*64)[0]],[371,407]);
function tm(b,k,n){
 let s=0,o=0;
 while(n){const a=n%b,h=a+s;s=a+Number(h>=b);o+=(h%b)**k;n=Math.floor(n/b);}
 return o+(s===b?1:s**k);
}
for(let n=0;n<100000;n++)assert.equal(tm(10,3,n),D(11*n));
for(let b=3;b<16;b++)for(let k=2;k<6;k++){
 let v=[];const fin=s=>s===b?1:s**k;
 for(let s=0;s<=b;s++)v.push([1,b-1].map(a=>((a+s)%b)**k+fin(a+Number(a+s>=b))-fin(s)).join(','));
 assert.equal(new Set(v).size,b+1);
}
assert.deepEqual(orbit(105)[1],[105,126,225,141,66,432,99,1458,702,351,153]);
console.log('golden shift clocks, digit cube basins, and minimal additive memory checked');
