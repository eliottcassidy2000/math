"use strict";
const A=require("node:assert/strict");
function mul(a,b){let c=0;while(b){if(b&1)c^=a;b>>=1;a<<=1;if(a&16)a^=19;}return c;}
function power(a,k){let b=1;while(k--)b=mul(b,a);return b;}
const z=power(2,3),w=power(2,5),caps=Array.from({length:3},(_,i)=>Array.from({length:5},(_,j)=>mul(power(w,i),power(z,j))));
A.equal(new Set(caps.flat()).size,15);
const edgeSet=new Set();
for(let i=0;i<3;i++){
 const C=caps[i], P=[];
 A.equal(C.reduce((u,v)=>u^v,0),0);
 for(let j=0;j<5;j++)for(let k=j+1;k<5;k++)P.push([C[j]^C[k],(1<<j)|(1<<k)]);
 A.equal(new Set(P.map(x=>x[0])).size,10);
 for(let [v,m] of P)A.ok(!C.includes(v));
 const edges=[];
 for(let j=0;j<10;j++)for(let k=j+1;k<10;k++){
  const [a,ma]=P[j],[b,mb]=P[k];A.equal(C.includes(a^b),!(ma&mb));
  if(C.includes(a^b)){edges.push([a,b]);edgeSet.add([a,b].sort((a,b)=>a-b).join(":"));}
 }
 A.equal(edges.length,15);
}
A.equal(edgeSet.size,45);
for(let i=0;i<3;i++)for(let j=0;j<5;j++)for(let k=0;k<3;k++)for(let l=0;l<5;l++)if(i!==k||j!==l)
 A.equal(edgeSet.has([caps[i][j],caps[k][l]].sort((a,b)=>a-b).join(":")),i===k||j===l);

const gg=(a,b)=>b?gg(b,a%b):a;
function tri(a,b,c){let N=a*b/2n,x=a*(c+a)/2n,y=a*x;A.equal(a*a+b*b,c*c);A.equal(y*y,x*x*x-N*N*x);
 const u=(x*x+N*N)**2n,v=4n*y*y,g=gg(u,v);A.equal(u/g,c*c);A.equal(v/g,4n);
 return [N,x,y,u/g,v/g].map(String);
}
const pts=[tri(21n,20n,29n),tri(35n,12n,37n),tri(21n,220n,221n)];
A.deepEqual(pts,[["210","525","11025","841","4"],["210","1260","44100","1369","4"],["2310","2541","53361","48841","4"]]);
A.equal(441n**2n*11n,231n**3n-210n**2n*231n);
function count(N,p){let S=new Set();for(let x=1;x<p;x++)S.add(x*x%p);let s=1;for(let x=0;x<p;x++){let z=((x*x*x-N*N*x)%p+p)%p;s+=z===0?1:S.has(z)?2:0;}return s;}
A.deepEqual([count(210,11),count(210,13)],[12,20]);

const mons=((p)=>{let n=p.length,bit=(a,q)=>{let r=(a%q+q)%q;for(let i=1;i<q;i++)if(i*i%q===r)return 0;return 1;};let B=p.map((x,i)=>p.map((y,j)=>i===j?0:bit(y,x)));for(let i=0;i<n;i++)B[i][i]=B[i].reduce((s,x)=>s^x,0);let M=Array.from({length:2*n},(_,i)=>Array.from({length:2*n},(_,j)=>i<n?(j<n?(i===j?bit(2,p[i]):0):(B[i][j-n]^(i===j-n?bit(2,p[i]):0))):(j<n?(B[j][i-n]^(i-n===j?bit(2,p[j]):0)):(i===j?bit(-1,p[i-n]):0))));let W=M.map(a=>a.slice()),k=0;for(let j=0;j<2*n;j++){let s=W.findIndex((a,i)=>i>=k&&a[j]);if(s<0)continue;[W[s],W[k]]=[W[k],W[s]];for(let i=k+1;i<2*n;i++)if(W[i][j])W[i]=W[i].map((x,z)=>x^W[k][z]);k++;}return {p,M:M.map(x=>x.join("")),W:W.map(x=>x.join("")),rank:k,nullity:2*n-k};});
const M=[mons([3,5,7]),mons([3,5,7,11])];
A.deepEqual(M.map(x=>x.nullity),[2,1]);
console.log({caps,pts,M});

const P=[525n,11025n],Q=[1260n,44100n];
const slope=(Q[1]-P[1])/(Q[0]-P[0]);
const X=slope*slope-P[0]-Q[0],Y=slope*(P[0]-X)-P[1];
A.deepEqual([slope,X,Y],[45n,240n,1800n]);
A.equal(X,15n*(113n+15n)/8n);
A.equal(Y*2n,15n*X);
A.equal(Y*Y,X*X*X-210n**2n*X);
function paths(a){let n=a.length,full=(1<<n)-1;
 function dp(i,s){if(!s)return 1;let k=0;for(let j=0;j<n;j++)if((a[i]&s)>>j&1)k+=dp(j,s^(1<<j));return k;}
 return a.reduce((k,_,i)=>k+dp(i,full^(1<<i)),0);
}
const seed3=[2,4,1],seed5=[10,4,9,2],strong15=[18,12,9,17,6];
const join=seed3.map(x=>x|120).concat(seed5.map(x=>x<<3));
A.deepEqual([paths(seed3),paths(seed5),paths(join),paths(strong15)],[3,5,15,15]);
