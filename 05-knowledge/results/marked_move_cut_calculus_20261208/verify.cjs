'use strict';

const assert=(v)=>{if(!v)throw Error("assert")};
const adj=(n,e)=>{const A=Array.from({length:n},()=>Array(n).fill(0)); for(let i=0,k=0;i<n;i++)for(let j=i+1;j<n;j++,k++){A[i][j]=e>>k&1;A[j][i]=1-A[i][j]}return A};
const paths=A=>{const n=A.length, m=(1<<n)-1, start=Array.from({length:m+1},()=>Array(n).fill(0)),end=Array.from({length:m+1},()=>Array(n).fill(0));for(let i=0;i<n;i++)start[1<<i][i]=end[1<<i][i]=1;for(let s=1;s<=m;s++)for(let i=0;i<n;i++)if(s>>i&1){let z=s^(1<<i);for(let j=0;j<n;j++)if(z>>j&1){start[s][i]+=A[i][j]*start[z][j];end[s][i]+=A[j][i]*end[z][j]}}return {start,end,H:end[m].reduce((a,b)=>a+b,0)}};
const profile=A=>{const n=A.length,m=(1<<n)-1,{H,start,end}=paths(A),W=Array.from({length:n},()=>Array(n).fill(0)),d=Array(n).fill(0);for(let s=1;s<m;s++)for(let i=0;i<n;i++)if(s>>i&1)for(let j=0;j<n;j++)if(!(s>>j&1)){let t=end[s][i]*start[m^s][j];W[i][j]+=t;W[j][i]+=t}for(let i=0;i<n;i++)for(let j=0;j<n;j++)d[i]+=A[i][j]*W[i][j];const F=u=>{let v=H;for(let i=0;i<n;i++)if(u>>i&1){v+=d[i];for(let j=i+1;j<n;j++)if(u>>j&1)v-=W[i][j]}return v};return {H,d,W,F}};
const app=(A,u)=>[...A.map((row,i)=>[...row,1-(u>>i&1)]),[...A.map((_,i)=>u>>i&1),0]];
const flip=(A,i,j)=>A.map((r,k)=>r.map((v,l)=>(k===i&&l===j)||(k===j&&l===i)?1-v:v));

const equal=(a,b)=>assert(JSON.stringify(a)===JSON.stringify(b));
for(let n=2;n<=4;n++)for(let e=0;e<1<<(n*(n-1)/2);e++){const A=adj(n,e),P=profile(A);for(let u=0;u<1<<n;u++)equal(P.F(u),paths(app(A,u)).H);for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)assert(P.W[i][j]>=2&&P.W[i][j]%2===0);}
const C=[[0,1,0],[0,0,1],[1,0,0]], CR=C.map((_,i)=>C.map((r,j)=>r[i]));
equal(Array.from({length:8},(_,i)=>profile(C).F(i)),Array.from({length:8},(_,i)=>profile(CR).F(i)));
equal([C,CR].map(A=>paths(app(flip(A,0,1),2)).H),[5,1]);
const p=profile(adj(6,83)); equal([26,26^6,26^48,26^6^48].map(p.F),[65,67,67,69]);
const car=n=>Array.from({length:n},(_,i)=>Array.from({length:n},(_,j)=>+((j-i+n)%n>0&&(j-i+n)%n<=n/2)));
const C5=car(5), C7=car(7);equal([profile(C5).F(3),profile(C5).F(10),profile(C7).F(5),profile(C7).F(6)],[41,43,559,561]);
const join=(A,B)=>[...A.map(r=>[...r,...B.map(()=>1)]),...B.map(r=>[...A.map(()=>0),...r])];
const J=profile(join(C5,C7)), J0=J.F(3|(5<<5));equal([J.F(10|(5<<5))-J0,J.F(3|(6<<5))-J0,J.F(10|(6<<5))-J0],[350,30,380]);
console.log("Checked the insertion ledger, loss after flips, commuting swaps and module scaling.");
