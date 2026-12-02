'use strict';
const assert=(x,m)=>{if(!x)throw Error(m)};
const equal=(a,b)=>a.length===b.length&&a.every((x,i)=>x===b[i]);
function board(p,S) {
 const d=Array(p).fill(0);
 for(const a of S)for(const b of S)d[(a-b+p)%p]++;
 const W=S.map(a=>S.reduce((v,b)=>v+d[(a-b+p)%p],0));
 return {d,W,L:W.reduce((v,w)=>v+w*w,0)};
}
function allRooks(p,S){
 let dp=Array(1<<p).fill(0n);dp[0]=1n;
 for(let i=0;i<p;i++){
  let next=dp.slice();
  for(let m=0;m<dp.length;m++)if(dp[m])for(const a of S){
   const b=1<<((a+i)%p);if(!(m&b))next[m|b]+=dp[m];
  }
  dp=next;
 }
 let q=Array(p+1).fill(0n);
 for(let m=0;m<dp.length;m++)q[m.toString(2).replaceAll('0','').length]+=dp[m];
 return q;
}
const P=[0,3,4,5,6,9], Q=[0,1,2,4,5,8];
const p=board(13,P),q=board(13,Q);
assert(equal(p.d,q.d),'13-frequency marked magnitudes');
const r=allRooks(13,P),t=allRooks(13,Q);
assert(equal(r.slice(0,7),t.slice(0,7)),'shared first six rook counts');
assert(r[7]-t[7]===2n*13n*BigInt(p.L-q.L)&&r[7]-t[7]===-156n,'rook seven');
assert(r[13]===471750n&&t[13]===474558n,'literal permanents');
const U=[0,6,7],V=[0,3,5],S=U.flatMap(x=>V.map(y=>x+y)),T=U.flatMap(x=>V.map(y=>x-y+5));
assert(new Set(S).size===9&&new Set(T).size===9,'no support collisions');
for(const n of [25,29,31,37,101,127]){
 const a=board(n,S),b=board(n,T);
 assert(equal(a.d,b.d),'large-order autocorrelation');
 assert(a.L===14659&&b.L===14681,'large-order signed domino difference');
}
function mask(A){return A.reduce((m,a)=>m|(1<<a),0);}
function supports(p){
 let n=(p-1)/2;const reps=new Set();
 for(let word=0;word<(1<<n);word++){
  const S=Array.from({length:n},(_,i)=>word>>i&1?i+1:p-i-1);
  let orbit=Infinity;
  for(let a=1;a<p;a++)orbit=Math.min(orbit,mask(S.map(x=>a*x%p)));
  reps.add(orbit);
 }
 return reps.size;
}
function phi(d){let n=0;for(let j=1;j<=d;j++){let a=j,b=d;while(b){[a,b]=[b,a%b]}if(a===1)n++;}return n;}
for(const p of [3,5,7,11,13,17,19]){
 let burnt=0;
 for(let d=1;d<p;d+=2)if((p-1)%d===0)burnt+=phi(d)*2**((p-1)/(2*d));
 assert(supports(p)===burnt/(p-1),'orbit formula');
}
console.log('Checked the exact order-13 permanents, the seventh-rook split, the stable nine-shift family and prime tournament orbit counts.');
