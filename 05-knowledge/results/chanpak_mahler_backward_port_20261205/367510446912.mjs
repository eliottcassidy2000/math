// Run: node 367510446912.mjs  (beside radix-5157.mjs).
import {readFileSync} from 'node:fs';
import assert from 'node:assert/strict';
const N=367510446912;
const pre=readFileSync(new URL('./radix-5157.mjs',import.meta.url),'utf8').split('const all8=')[0];
const cube=new Function(pre+`
const A=prep([216,161,131,134,142,157,190,0]), B=prep([232,197,129,134,143,158,188,0]);
const P0=prep(P), prefixRows=[P0.row(130),P0.row(9)];
function H(p,a,b){
 const [N,M]=[0,1].map(j=>mul(mul(p[j],a[j]),b[j]));
 return N[3]+N[4]+N[6]+N[7]+N[1]+N[4]+M[0]+2*M[1]+M[3]+2*M[4];
}
return Array.from({length:64},(_,m)=>{
 const L=[2,3,4,5,7].reduce((s,i,j)=>s+((m>>j&1)<<i),0), R=(m>>5&1)*128;
 const x=[A.row(3|L),B.row(68|R)], y=[A.row(64|L),B.row(35|R)];
 if(A.D.reduce((s,u,i)=>s+u*((3>>i&1)-(64>>i&1)),0)!==2578)throw Error("digit 0");
 if(B.D.reduce((s,u,i)=>s+u*((68>>i&1)-(35>>i&1)),0)!==-248)throw Error("digit 1");
 return prefixRows.flatMap(p=>[H(p,...x),H(p,...y)]);
});`)();
assert(cube.flat().every(Number.isSafeInteger));
assert.equal(new Set(cube.flat()).size,256);
const coeff=[1372928,1410624,1086240,818400,4263120,44324415];
let codes=[];
for(const [m,[x,y,X,Y]] of cube.entries()){
 const g=13443692936-120*coeff.reduce((s,c,j)=>s+c*(m>>j&1),0);
 assert.equal(X-x,g); assert.equal(Y-y,g-29760);
 assert.equal(x%6,5);assert.equal(y%6,5);assert.equal(X%6,1);assert.equal(Y%6,1);
 codes.push((13443692936-g)/120);
}
assert.deepEqual(cube[1].map((x,i)=>x-cube[0][i]),[N,N+2930613288,N-164751360,N+2930613288-164751360]);
for(let m=1;m<=106;m++)assert.equal(new Set(codes.map(x=>x%m)).size===64,m===106);
assert.equal(new Set(codes.map(x=>x%53)).size,44);
assert.equal(new Set(codes.map(x=>x%4096)).size<64,true);
assert.equal(new Set(codes.map(x=>x%8192)).size,64);
const heights=cube.flat().sort((a,b)=>a-b);
assert.equal(Math.min(...heights.slice(1).map((a,i)=>a-heights[i])),16875968);
function g(v){if(!v)return 1;const k=Math.floor(v/2);return g(k)+(v%2?0:k+k%2)}
const joins=[[273445273,12607,21589],[1914116911,25185,53828],[N-1,139520,2005493],[N+1,360109,812408],[N-7,156146,1515084],[N-21,64737,5111747],[N+21,543462,553221]];
for(const [n,u,v] of joins)assert.equal((1+u)*(1+v)+g(u)*g(v)-(1-u%2)*(1-v%2),n);
const T=j=>j*(j+1)*(j+2)/6,O=j=>j*(2*j*j+1)/3,C=j=>j**3;
const totals=(f,r)=>r.reduce((s,j)=>s+f(j),0);
const a=[19,14,85,9636,10941],b=[21,8,85,9636,10941],c=[1682,1188,2381,6070,6751],d=[1681,1190,2381,6070,6751];
assert.deepEqual([totals(T,a),totals(T,b),totals(O,c),totals(O,d)],[N,N+1,N,N+1]);
assert.equal(totals(j=>O(j+1),a),totals(j=>O(j+1),b));
assert.equal(totals(j=>T(j-1),c),totals(j=>T(j-1),d));
function noThree(f,n){
 const a=[]; for(let i=0;f(i)<=n;i++)a.push(f(i));
 for(let i=a.length-1;i>=0&&3*a[i]>=n;i--)
 for(let l=0,h=i;l<=h;){
  const x=a[i]+a[l]+a[h];
  if(x===n)return false;
  if(x<n)l++;else h--;
 }
 return true;
}
const arr=[
 [T,[286,376,718,13014],[13004,186,770,1716],[13004,877,1007,1563]],
 [O,[597,915,1247,8185],[8165,227,1242,1710],[8165,639,1039,1770]],
 [C,[27,142,517,7162],[6841,327,2068,3376],[6841,1792,2692,2806]],
];
for(const [f,r,s,t] of arr){
 assert(noThree(f,N)&&noThree(f,N+1));
 assert.deepEqual([totals(f,r),totals(f,s),totals(f,t)],[N,N,N+1]);
}
const isPrime=m=>{for(let p=2;p*p<=m;p++)if(m%p===0)return false;return m>=2};
for(const [z,ps] of [[N,[2,2,2,2,2,2,3,7,273445273]],[N-1,[17,2063,10479041]],[N+1,[457,16073,50033]]]){
 assert(ps.every(isPrime));assert.equal(ps.reduce((a,b)=>a*b,1),z);
}
function cycle(sign){
 let x=N, seen=new Map;
 while(!seen.has(x)){seen.set(x,seen.size);x=x%2?(3*x+sign)/2:x/2}
 return [x,seen.get(x),seen.size-seen.get(x)];
}
assert.deepEqual(cycle(1),[2,166,2]);
assert.deepEqual(cycle(-1),[1,162,1]);
console.log('Verified all 64 receipts, smallest modulus, seven tournament heights, Pollock transfers/minima, prime factors, and two Collatz clocks.');
