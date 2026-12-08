'use strict';
// Integer and Boolean carriers for the mathematical dictionary. Small clocks use dense arrays.
const mod=(x,m)=>((x%m)+m)%m;
const gcd=(a,b)=>b===0n?(a<0n?-a:a):gcd(b,a%b);
const add=(A,B)=>A.map((r,i)=>r.map((x,j)=>x+B[i][j]));
const mul=(A,B,zero=0n,plus=(a,b)=>a+b,times=(a,b)=>a*b)=>
 A.map(r=>B[0].map((_,j)=>r.reduce((s,x,k)=>plus(s,times(x,B[k][j])),zero)));
const bool=(A,B)=>mul(A,B,0n,(a,b)=>a||b,(a,b)=>a&&b);
const range=n=>Array.from({length:n},(_,i)=>i);
const rel=(M,N,ok)=>range(M).map(i=>range(N).map(j=>+ok(i,j)));
const graph=(M,N,f)=>rel(M,N,(i,j)=>f(i)===j);
const guard=(b,e)=>range(Number(b)).reduce((g,d)=>gcd(g,BigInt(d)**e-BigInt(d)),b-1n);
const digitRelation=(M,N,b,e)=>{const g=Number(gcd(gcd(BigInt(M),BigInt(N)),guard(b,e)));return rel(M,N,(i,j)=>(i-j)%g===0);};
function digitPower(n,b,e){let y=0n;while(n){y+=(n%b)**e;n/=b;}return y;}
function digitHistogram(k,b,e,M,N){
 const m=BigInt(M),n=BigInt(N);let v=rel(M,N,(i,j)=>i===0&&j===0).map(row=>row.map(BigInt));
 let place=1n%m;
 for(let i=0;i<k;i++){
  const w=v.map(row=>row.map(()=>0n));
  for(let d=0n;d<b;d++)for(let r=0;r<M;r++)for(let s=0;s<N;s++)w[Number((BigInt(r)+place*d)%m)][Number((BigInt(s)+d**e)%n)]+=v[r][s];
  v=w;place=place*b%m;
 }
 return v;
}
// For unit modulus m, the high-only inverse into r. Use when output can buy the chosen trades.
function highInverse(b,e,m,r,Y,width=0n){
 let T=1n,phase=b%m;while(phase!==1n%m){phase=phase*b%m;T++}
 const delta=[b-1n,...range(Number(b)-2).map(j=>{const d=BigInt(j+2);return d-d**e})];
 const from=new Map([[0n,[]]]),v=[0n];
 for(let i=0;i<v.length;i++)delta.forEach((d,j)=>{const s=mod(v[i]+d,m);if(!from.has(s)){from.set(s,[...from.get(v[i]),j]);v.push(s)}});
 const w=from.get(mod(r-Y,m));if(!w)throw Error('incompatible residue');
 let rem=Y, ans=0n,i=width+1n;
 for(const j of w){if(j===0){ans+=b**(i*T+1n);rem--;}else{const d=BigInt(j+1);ans+=d*b**(i*T);rem-=d**e;}i++;}
 if(rem<0n)throw Error('insufficient budget');
 while(rem>0n){ans+=b**(i*T);rem--;i++;}
 return ans;
}
function exactInverse(b,e,M,r,Y){
 let m=M,g=gcd(m,b);while(g!==1n){m/=g;g=gcd(m,b)}
 let power=1n,width=0n;while(power%(M/m)!==0n){power*=b;width++;}
 const suffix=mod(r,power),rest=Y-digitPower(suffix,b,e);
 return suffix+highInverse(b,e,m,mod(r-suffix,m),rest,width);
}
function wordGuard(M,word){return word.reduce((d,[b,e])=>gcd(d,guard(b,e)),M);}
const wordRelation=(M,word)=>{const g=Number(wordGuard(BigInt(M),word));return rel(M,M,(i,j)=>(i-j)%g===0);};
const affineCompose=([a,c],[b,d],m)=>[mod(b*a,m),mod(b*c+d,m)];
function pisano(m){let a=0,b=1%m,t=0;do{[a,b]=[b,(a+b)%m];t++;}while(a!==0||b!==1%m);return t;}
function pack(M){
 const n=M.length;
 const U=rel(n+1,n+1,(i,j)=>j===i+1 || j>i+1&&M[i][j-1] || i>j+1&&!M[j][i-1]);
 const L=rel(n+1,n+1,(i,j)=>j===i+1 || j>i+1&&M[j-1][i] || i>j+1&&!M[i-1][j]);
 return {U,L,diag:M.map((r,i)=>r[i])};
}
const unpack=({U,L,diag})=>diag.map((x,i)=>diag.map((_,j)=>i===j?x:i<j?U[i][j+1]:L[j][i+1]));
if(typeof module!=='undefined'&&typeof require!=='undefined'){
 module.exports={mod,gcd,mul,bool,rel,graph,guard,digitRelation,digitPower,digitHistogram,highInverse,exactInverse,wordGuard,wordRelation,affineCompose,pisano,pack,unpack};
 if(require.main!==module) return;
}
const assert=require('node:assert/strict');
assert.deepEqual([10,11,12,19,20,50].map(pisano),[60,10,24,18,60,300]);
assert.deepEqual([[10n,3n],[11n,5n],[16n,5n],[7n,4n],[7n,3n]].map(([b,e])=>guard(b,e)),[3n,10n,15n,2n,6n]);
const R=digitRelation(30,30,11n,5n),S=digitRelation(30,30,16n,5n);
assert.deepEqual(bool(R,S),rel(30,30,(i,j)=>(i-j)%5===0));
for(const [b,e,m,r,Y] of [[7n,4n,5n,3n,102n],[10n,3n,27n,16n,52n],[3n,2n,7n,5n,27n],[2n,3n,9n,2n,19n]]){
 const x=highInverse(b,e,m,r,Y);assert.equal(x%m,r);assert.equal(digitPower(x,b,e),Y);
}
assert.deepEqual(wordRelation(30,[[11n,5n],[16n,5n]]),bool(R,S));
for(const [b,e,m,r,Y] of [[10n,3n,54n,1n,73n],[4n,3n,108n,23n,47n]]){
 const x=exactInverse(b,e,m,r,Y);assert.equal(x%m,r);assert.equal(digitPower(x,b,e),Y);
}
const H=digitHistogram(4,10n,3n,9,9),ref=Array.from({length:9},()=>Array(9).fill(0n));
for(let n=0;n<10000;n++)ref[n%9][Number(digitPower(BigInt(n),10n,3n)%9n)]++;
assert.deepEqual(H,ref);
assert.deepEqual(H.map(z=>z.map(x=>+(x>0n))),digitRelation(9,9,10n,3n));
for(let e=0;e<512;e++){
 const M=rel(3,3,(i,j)=>e>>(3*i+j)&1),P=pack(M);assert.deepEqual(unpack(P),M);
 const transpose=M[0].map((_,i)=>M.map(r=>r[i]));assert.deepEqual(pack(transpose).U,P.L);
}
const affine1=[3n,1n],affine2=[2n,4n];
assert.deepEqual(affineCompose(affine1,affine2,17n),[6n,6n]);
console.log('Verified rectangular digit guards, exact inverse sources, Boolean composition, Pisano controls and marked square unpacking.');
