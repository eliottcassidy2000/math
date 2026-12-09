'use strict';

const assert = (x,m)=>{if(!x)throw Error(m);};
const eq = (a,b)=>assert(JSON.stringify(a)===JSON.stringify(b),JSON.stringify([a,b]));
const R=n=>Array.from({length:n},(_,i)=>i), m=(x,n=3)=>(x%n+n)%n;
const A=[1,0,0],B=[0,1,0],C=[0,0,1],I=[0,0,0];
function mul([i,j,k],[s,t,u]){return [m(i+s),m(j+t),m(k+u-j*s+Math.floor((i+s)/3))];}
const G=R(27).map(i=>[i%3,Math.floor(i/3)%3,Math.floor(i/9)]);
const pw=(a,n)=>{let z=I;for(let i=0;i<n;i++)z=mul(z,a);return z;};
const word=(...w)=>w.reduce(mul,I),inv=a=>G.find(b=>word(a,b).join()==I.join());
eq(pw(A,3),C);eq(word(A,B,inv(A),inv(B)),C);
for(const a of G)for(const b of G)for(const c of G)eq(word(word(a,b),c),word(a,word(b,c)));
const digits=x=>[x%3,Math.floor(x/3)%3,Math.floor(x/9)], e=a=>a.reduce((s,x,i)=>s+m(x)*3**i,0);
const plus=(a,b)=>e(digits(a).map((x,i)=>x+digits(b)[i]));
const minus=(a,b)=>e(digits(a).map((x,i)=>x-digits(b)[i]));
function fmul(a,b){let z=Array(5).fill(0);digits(a).forEach((x,i)=>digits(b).forEach((y,j)=>z[i+j]+=x*y));for(let i=4;i>=3;i--){z[i-3]+=z[i];z[i-2]+=z[i];}return e(z.slice(0,3));}
const fp=(a,n)=>{let z=1;while(n--)z=fmul(z,a);return z;};
const apply=([i,j,k],x)=>{x=plus(x,plus(fmul(j,7),fmul(k,2)));while(i--)x=plus(9,fp(x,3));return x;};
const edge=(a,b)=>fp(minus(b,a),13)===1;
eq(new Set(G.map(a=>apply(a,0))).size,27);
for(let a of G)for(let b of G)for(let x of R(27)){
 eq(apply(word(a,b),x),apply(a,apply(b,x)));
 eq(edge(x,apply(b,0)),edge(apply(a,x),apply(a,apply(b,0))));
}
const steps=[A,inv(B),word(inv(A),B)];
eq(steps.map(x=>apply(x,0)),[9,5,22]);assert(steps.every(x=>edge(0,apply(x,0))),'directed triangle lifts');
eq(word(...steps),inv(C));eq(word(steps[0],steps[2],steps[1]),I);
const seen = Array(27).fill(0);for(let a of steps)for(let b of steps)for(let c of steps){const [i,j,k]=word(a,b,c);seen[i+3*j+9*k]++;}
eq([seen[0],seen[9],seen[18]],[4,1,4]);
const aff=([i,j,k],x)=>m(i+3*k+7**j*x,9);
eq(new Set(G.map(a=>[aff(a,0),aff(a,1)].join())).size,27);
for(const a of G)for(const b of G)for(let x of R(9))eq(aff(word(a,b),x),aff(a,aff(b,x)));
const mm=(A,B)=>[A[0]*B[0]+A[1]*B[2],A[0]*B[1]+A[1]*B[3],A[2]*B[0]+A[3]*B[2],A[2]*B[1]+A[3]*B[3]].map(x=>m(x,27));
const J=[1,0,0,1], mp=(A,i)=>{let z=J;while(i--)z=mm(z,A);return z;};
const X=mp([2,-1,1,0],3),Y=mp([1,2,0,1],3),Z=[X,Y,mp(X,8),mp(Y,8)].reduce(mm,J);
const lift=(i,j,k)=>[mp(X,i),mp(Y,j),mp(Z,k)].reduce(mm,J);
const normal=new Map();for(let i of R(9))for(let j of R(9))for(let k of R(3))normal.set(lift(i,j,k).join(),[i,j,k]);
eq(normal.size,243);
const map=([i,j,k])=>[i%3,j%3,m(k+Math.floor(i/3))];
for(const [key,a] of normal)for(const [b,y] of [[X,A],[Y,B],[Z,C]])eq(map(normal.get(mm(key.split(',').map(Number),b).join())),word(map(a),y));
const close=[10,23,14,18,17,26,2], e7=(i,j)=>edge(close[i],close[j]);
for(let i of [0,2,4])for(let j of [1,3,5])assert(e7(i,j)&&e7(j,6)&&e7(6,i),'cyclic blowup');
const p=[1,1,1,1,1,1,3];
for(let i of R(7))eq(p.reduce((s,w,j)=>s+w*(+e7(i,j)- +e7(j,i)),0),0);
console.log('Checked Paley, affine, and Berggren transports and the closure balance.');

const degs=x=>x.map(y=>y.reduce((s,t)=>s+ +t,0));
const D=R(7).map(i=>R(7).map(j=>e7(i,j)));eq(degs(D),[4,2,4,2,4,2,3]);
const dp=Array.from({length:128},()=>Array(7).fill(0));
for(let i=0;i<7;i++)dp[1<<i][i]=1;
for(let s=1;s<128;s++)for(let i=0;i<7;i++)if(s>>i&1)for(let j=0;j<7;j++)if(!(s>>j&1)&&D[i][j])dp[s|1<<j][j]+=dp[s][i];
eq(dp[127].reduce((s,t)=>s+t),99);
// Exact degree tests: (x+y^3)^3 and (y+x^3)^3.
const Cb=[1,3,3,1];
eq(Cb.slice(1).map((a,i)=>[5+2*i,a]),[[5,3],[7,3],[9,1]]);
eq(Cb.slice(1).map((a,i)=>[5+2*i,a%3]).filter(x=>x[1]),[[9,1]]);
console.log('Verified 4:1:4 returns, 99 paths and quintic/nonary jet thresholds.');

let dist=Array(27).fill(0n);dist[0]=1n;
for(let n=1;n<=36;n++){
 const next=Array(27).fill(0n);
 for(let i=0;i<27;i++)for(const h of steps){
  const [a,b,c]=word(G[i],h);next[a+3*b+9*c]+=dist[i];
 }
 dist=next;
 if(n%3===0){
  const k=BigInt(n/3), t=(-3n)**k, b=(3n**BigInt(n-1)-t)/3n;
  for(let j=0;j<3;j++)assert(dist[9*j]===b+(n/3%3===j?t:0n),'all-lap return formula');
 }
}
console.log('Exact central mixing law replayed through 36 steps.');
