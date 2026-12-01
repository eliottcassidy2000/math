"use strict";
const assert = require("node:assert/strict");
const Q = [20,1,2,7,14], X = 0, Y = 2;
const edge = (a,b) => (Q[a] >> b) & 1;
const supports = [0,1,2,3,4].filter(i => i !== X && i !== Y);
const coeff = new Map();
function words(last, a, b, mask) {
  if (mask === 7 && a && b) coeff.set(10*a+b, (coeff.get(10*a+b) || 0n)+1n);
  const ok = v => last < 0 || edge(last,v);
  if (a < 3 && ok(X)) words(X,a+1,b,mask);
  if (b < 3 && ok(Y)) words(Y,a,b+1,mask);
  for (let i=0; i<3; ++i) if (!(mask>>i&1) && ok(supports[i]))
    words(supports[i],a,b,mask | 1<<i);
}
words(-1,0,0,0);
assert.deepEqual([...coeff].sort((a,b)=>a[0]-b[0]),[
  [11,9n],[12,3n],[21,10n],[22,6n],[31,2n],[32,2n]]);
function slots(L,t,b,r) {
  let z=0n;
  for(let j=0;j<=r;++j){
    const v=BigInt(j);
    z += BigInt((r-j)%2 ? -1 : 1) * BigInt(r===3 && j>0 && j<3 ? 3 : r===2 && j===1 ? 2 : 1)
      * (v**BigInt(L-4*t-3*b)) * ((v**4n+4n*v*v)**BigInt(t)) * ((v**3n+2n*v)**BigInt(b));
  }
  return z;
}
function F(L,t,u,b=0) {
  const p=[0n,...[1,2,3].map(r=>slots(L,t,b,r))];
  const q=[0n,...[1,2,3].map(r=>slots(L,u,0,r))];
  return [...coeff].reduce((z,[k,c])=>z+c*p[Math.floor(k/10)]*q[k%10],0n);
}
function direct(t,u) {
  const V=[];
  for(let i=0;i<5;++i) for(let j=0;j<([X,Y].includes(i)?4:1);++j) V.push([i,j]);
  const n=V.length, M=1<<n;
  const dp=Array.from({length:M},()=>Array(n).fill(0n));
  for(let i=0;i<n;++i) dp[1<<i][i]=1n;
  function arc(i,j){
    const [a,b]=V[i], [c,d]=V[j];
    if(a!==c) return edge(a,c);
    const flip=(a===X?t:u) && Math.abs(b-d)===3;
    return flip ? b>d : b<d;
  }
  for(let m=1;m<M;++m) for(let i=0;i<n;++i) if(dp[m][i])
    for(let j=0;j<n;++j) if(!(m>>j&1) && arc(i,j)) dp[m|1<<j][j]+=dp[m][i];
  return dp[M-1].reduce((a,b)=>a+b,0n);
}
const vals=[];
for(let u=0;u<2;++u) for(let t=0;t<2;++t){
  let h=F(4,t,u); assert.equal(h,direct(t,u)); vals.push(h.toString());
}
console.log("four corners (0,0), (1,0), (0,1), (1,1):", vals.join(", "));
function v2(x) {
  assert(x!==0n);
  let s=0; while(x%2n===0n) {x/=2n; ++s;} return s;
}
const L=128, n=16;
const grid=Array.from({length:n},(_,u)=>Array.from({length:n},(_,t)=>F(L,t,u)));
const d=(t,u,a,b)=>grid[u+b][t+a]-grid[u+b][t]-grid[u][t+a]+grid[u][t];
for(let u=0;u<n;++u) for(let t=0;t<n;++t)
  for(let a=1;t+a<n;++a) for(let b=1;u+b<n;++b)
    assert.equal(v2(d(t,u,a,b)),4+v2(BigInt(a))+v2(BigInt(b)));
for(let m=3;m<=8;++m){
  const L=2**m+4, mask=(1n<<BigInt(m))-1n, residues=new Set;
  for(let b=0;b<2;++b) for(let e=0;e<2;++e)
    for(let t=0;t<2**(m-3);++t){
      const h=F(L,t+e,t,b);
      assert.equal(h%2n,1n);
      residues.add((h&mask).toString());
      for(let k=0;t+2**k<2**(m-3);++k)
        assert.equal(v2(F(L,t+2**k+e,t+2**k,b)-h),k+3);
    }
  assert.equal(residues.size, 2**(m-1));
}
function symbol(a,p){
  for(let j=1;j<p;++j) if(j*j%p===a%p)return 1;
  return -1;
}
for(let p of [3,5,7,11,13,17,19,23,29,31])
  for(let q of [3,5,7,11,13,17,19,23,29,31]) if(p!==q){
    let below=0n, above=0n;
    for(let i=1;i<=(p-1)/2;++i) for(let j=1;j<=(q-1)/2;++j){
      const area=d(i-1,j-1,1,1)/16n;
      if(j*p<i*q) below+=area; else above+=area;
    }
    assert.equal(below%2n===0n?1:-1,symbol(q,p));
    assert.equal(above%2n===0n?1:-1,symbol(p,q));
  }
console.log("All lattice cells and rectangles, diagonal selectors through depth eight, and ordered prime pairs through 31 passed.");

const side=[1,3], S=[0,2,4];
const w2=new Map();
function wr(last,a,b,mask){
 if(mask===7&&a&&b) w2.set(10*a+b,(w2.get(10*a+b)||0)+1);
 const ok=v=>last<0||edge(last,v);
 if(a<4&&ok(side[0]))wr(side[0],a+1,b,mask);
 if(b<4&&ok(side[1]))wr(side[1],a,b+1,mask);
 for(let i=0;i<3;i++)if(!(mask>>i&1)&&ok(S[i]))wr(S[i],a,b,mask|1<<i);
}
wr(-1,0,0,0);
assert.deepEqual([...w2].sort((a,b)=>a[0]-b[0]),[[11,9],[12,3],[21,5],[22,2]]);
function direct2(t,u){
 const V=[];
 for(let i=0;i<5;i++)for(let j=0;j<(side.includes(i)?5:1);j++) V.push([i,j]);
 const n=V.length, M=1<<n;
 const dp=Array.from({length:M},()=>Array(n).fill(0n));
 for(let i=0;i<n;i++)dp[1<<i][i]=1n;
 function arc(i,j) {
   const [a,b]=V[i],[c,d]=V[j];
   if(a!==c)return edge(a,c);
   const flip=(a===side[0]?t:u)&&Math.min(b,d)===0&&Math.max(b,d)===3;
   return flip?b>d:b<d;
 }
 for(let m=1;m<M;m++)for(let i=0;i<n;i++)if(dp[m][i])
   for(let j=0;j<n;j++)if(!(m>>j&1)&&arc(i,j))dp[m|1<<j][j]+=dp[m][i];
 return dp[M-1].reduce((a,b)=>a+b,0n);
}
function exact2(x,X,y,Y){return x*y+X*y-x*Y+2n*X*Y;}
const four2=[2049n,4005n,4197n,8217n];
for(let u=0;u<2;u++)for(let t=0;t<2;t++){
 assert.equal(four2[t+2*u],direct2(t,u));
 assert.equal(four2[t+2*u],exact2(t?5n:1n,t?64n:32n,u?5n:1n,u?64n:32n));
}
function window2(k) {
 let z=2n**BigInt(k+2);
 for(let r=1;r<=k;r+=2){
   let c=1n; for(let i=1;i<=r;i++) c=c*BigInt(k-i+1)/BigInt(i);
   z+=2n*c*2n**BigInt(k+1-r);
 }
 return z;
}
for(let m=3;m<=10;m++){
 const M=1<<m, mod=BigInt(M), seen=new Set();
 for(let bits=0;bits<M/2;bits++){
   let x=1n,y=1n,X=mod,Y=mod;
   for(let j=1;j<m;j++){
     const k=j<3?j:j-1, on=(bits>>(j-1)&1);
     const a=on?1n+2n**BigInt(k):1n, A=on?window2(k):2n**BigInt(k+2);
     x*=a; X*=A;
     if(j>=3){y*=a;Y*=A;}
   }
   seen.add(exact2(x,X,y,Y)%mod);
 }
 assert.equal(seen.size,M/2);
 for(const r of seen)assert.equal(r%2n,1n);
}
console.log("The supplementary-law square and quadratic-size paired selector passed.");
