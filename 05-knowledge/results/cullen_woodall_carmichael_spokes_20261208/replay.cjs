'use strict';
// Run with: node replay.cjs
const eq=(a,b,label)=>{if(JSON.stringify(a)!==JSON.stringify(b))throw Error(label+': '+JSON.stringify([a,b]));};
function H(rows){const n=rows.length,F=(1<<n)-1,D=new Int32Array((F+1)*n);for(let j=0;j<n;j++)D[(1<<j)*n+j]=1;for(let s=1;s<F;s++)for(let x=s;x;x&=x-1){const k=31-Math.clz32(x&-x),v=D[s*n+k];if(v)for(let y=rows[k]&~s;y;y&=y-1){let z=y&-y;D[(s|z)*n+31-Math.clz32(z)]+=v;}}return D.slice(F*n).reduce((a,b)=>a+b,0);}
function apex(s,U){const n=s+1,A=Array.from({length:n},(_,i)=>((1<<n)-(1<<(i+1)))|(!U.includes(i)?1<<n:0));return [...A,U.reduce((x,i)=>x|(1<<i),0)];}
function add(a,b){return [...a.map((r,i)=>r|(((b>>i&1)^1)<<a.length)),b];}
function scan(s,U){let S=new Set(U),h=1n;for(let i=0;i<=s;i++){if(S.has(i)){h+=i===s?0n:1n<<BigInt(s-i);for(const j of U)if(j<i)h-=(1n<<BigInt(i-j-1))+BigInt(i===j+1);}}return h;}
for(let s=4;s<=80;s++){let j=Math.floor((s-1)/2);if(s%2===0)j=s/2;let k=s+1-j,C=(1n<<BigInt(s))+1n,t=(1n<<BigInt(s-j))-(1n<<BigInt(j-1));for(const [U,y] of [[[0],C],[[0,j],C+t],[[0,k],C-t],[[0,j,k],C-2n]]){eq(String(scan(s,U)),String(y),'symbolic apex reader');if(s<=10)eq(H(apex(s,U)),Number(y),'literal path DP');}}
const A=[16,5,17,7,74,31,175,63];eq(H(A),63,'old board');eq(H(add(add(A,1),2)),385,'induced order10 Cullen child');
function pow(a,n,m){let x=1n;for(a%=m;n;n>>=1n,a=a*a%m)if(n&1n)x=x*a%m;return x;}
function wheel(Q,L){let c=[],w=[],tr=[];for(let n=0;n<L;n++){let y=BigInt(n)*pow(2n,BigInt(n),BigInt(Q))%BigInt(Q);if(y===1n)w.push(n);if(y===BigInt(Q-1))c.push(n);}for(let t=0;t<L;t+=Q)if(pow(2n,BigInt(t),BigInt(Q))===BigInt(Q-1))tr.push(t);const set=new Set(w);const p=Array.from({length:L},(_,i)=>i+1).find(t=>L%t===0&&w.every(n=>set.has((n+t)%L)));eq(p,L,'least W period');return [c,w,tr];}
eq(wheel(63,126),[[31,110],[4,65],[]],'63 wheel');eq(wheel(125,500),[[66,203,217,264],[14,316,453,467],[250]],'125 wheel');eq(wheel(127,889),[[125,126,190,250,619,627,730],[64,131,143,389,510,667,763],[]],'127 wheel');
for(let n=0;n<42;n++){const Y=[0,1,2].map(i=>BigInt(n+i)*pow(2n,BigInt(n+i),7n)%7n);eq(Y.every(x=>x===1n||x===6n),n%21===4,'three hits mod7');}
const b2=m=>(pow(2n,m,m)-2n+m)%m;
eq([63n,65n,125n,127n,383n,385n,341n,561n,1105n,3315n].map(n=>Number(b2(n))),[6,30,55,0,0,140,0,0,0,6],'triangle reader defects');
function p3(t,m){return (2n*pow(3n,t,m)+4n*pow(2n,t,m)-5n+m)%m;}
for(let i=2n;i<=5n;i++){const N=(1n<<(1n<<i))+1n,t=(N+1n)/2n;eq(String(b2(N)),'0','full triangle return');eq(p3(t,N)===N-3n,i<5n,'signed half return');}
eq(String(p3(2147483649n,4294967297n)),'61945821','F5 exact residue');
for(let t=1;t<=5;t++){const build=(b)=>{const n=b+t,B=Array.from({length:n},()=>0);for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)if(i<t&&j>=t&&((j-t)&1))B[j]|=1<<i;else B[i]|=1<<j;return B;};eq(H(build(2)),2**t+1,'triangle');eq(H(build(4)),2*3**t+4*2**t-5,'four outside sites');}
console.log('PASS: marked spokes, clock periods, 63/385 witnesses, Carmichael probe controls, signed Fermat return');

function literalPaths(a){const R=[];function walk(w,S){if(w.length===a.length){R.push(w.join(','));return;}for(let i=0;i<a.length;i++)if(!(S>>i&1)&&(!w.length||(a[w[w.length-1]]>>i&1)))walk([...w,i],S|(1<<i));}walk([],0);return R.sort();}
function Wwords(s){const j=Math.floor(s/2),k=s+1-j, rows=apex(s,[0,j,k]),x=s+1,A=[];
function path(B){const U=new Set(B);return [...B,x,...Array.from({length:s+1},(_,i)=>i).filter(i=>!U.has(i))].join(',');}
const missing=[];
for(let mask=1;mask<1<<s;mask++){const B=Array.from({length:s},(_,i)=>i+1).filter(i=>mask>>(i-1)&1), i=B[B.length-1];
if(i!==j&&i!==k){A.push(path(B));continue;}
const q=s+1-i,S=B.slice(0,-1).map(z=>s+1-z).sort((a,b)=>a-b), l=S.length?S[S.length-1]:q-1;
if(l===j||l===k){missing.push(B);continue;}
const before=Array.from({length:q},(_,i)=>i).filter(i=>i!==l).concat(S);if(!S.length)before.push(l);A.push(path(before));
}
A.push([x,...Array.from({length:s+1},(_,i)=>i)].join(','),[...Array.from({length:s+1},(_,i)=>i),x].join(','));
eq(A.sort(),literalPaths(rows),'word-reflection literal bijection');
eq(missing.map(x=>x.join(',')).sort(),(s%2===0?[[j],[j,k]]:[[j,k],[j,j+1,k]]).map(x=>x.join(',')).sort(),'two named deletions');
}
for(let s=4;s<=9;s++)Wwords(s);

const L383=[254,508,376,368,224,320,128,300,81];
const L385=[254,508,120,368,224,320,128,300,85];
eq([H(L383),H(L385)],[383,385],'physical n=6 flank adjacency');
const f0=new Set(literalPaths(L383)), f1=new Set(literalPaths(L385));
const lost=[...f0].filter(x=>!f1.has(x)), gain=[...f1].filter(x=>!f0.has(x));
eq([lost.length,gain.length,f0.size-lost.length],[47,49,336],'marked arc exchange');
eq(wheel(65,780),[[4,57,66,97,146,163,197,323,324,646,723,764],[256,333,374,394,447,456,487,536,553,587,713,714],[390]],'65 wheel');
console.log('PASS: named two-path deletion, 383/385 arc exchange, and 65 mirror square');
