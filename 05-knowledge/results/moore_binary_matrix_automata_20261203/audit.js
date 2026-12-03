"use strict";

function dyn3(q){const add=(a,b)=>Array.from({length:Math.max(a.length,b.length)},(_,i)=>(a[i]||0)+(b[i]||0));const mult=(a,b)=>{let v=Array(a.length+b.length-1).fill(0);for(let i=0;i<a.length;i++)for(let j=0;j<b.length;j++)v[i+j]+=a[i]*b[j];return v;};let f=[0,1];for(let i=0;i<3;i++)f=add([q],mult(f,f).map(z=>-z));f[1]--;
 const g=[q,-1,-1],t=Array(7).fill(0);
 for(let i=8;i>=2;i--){const z=-f[i];t[i-2]=z;for(let j=0;j<=2;j++)f[i-2+j]-=z*g[j];}if(f.some(Boolean))throw Error('division');
 return t;}
function fac(a,p){let mod=x=>((x%p)+p)%p;a=a.map(mod);let remain=a.slice(),L=[];
 const trim=a=>{while(a.length>1&&a.at(-1)===0)a.pop();return a;};
 const remainder=(A,B)=>{A=A.slice();while(A.length>=B.length){let n=A.length-B.length,k=A.at(-1);for(let j=0;j<B.length;j++)A[n+j]=mod(A[n+j]-k*B[j]);trim(A);if(A.length===1&&!A[0])break;}return A;};
 const quotient=(A,B)=>{A=A.slice();let Q=Array(A.length-B.length+1).fill(0);while(A.length>=B.length){let n=A.length-B.length,k=A.at(-1);Q[n]=k;for(let j=0;j<B.length;j++)A[n+j]=mod(A[n+j]-k*B[j]);trim(A);if(A.length===1&&!A[0])break;}return Q;};
 for(let d=1;d<=Math.floor(a.length/2);d++)for(let o=0;o<p**d&&remain.length>1;o++){const g=Array.from({length:d},(_,i)=>Math.floor(o/p**i)%p).concat([1]);while(remain.length>=g.length&&!remainder(remain,g).some(Boolean)){remain=quotient(remain,g);L.push(g);}}
 if(remain.length>1)L.push(remain);return L.map(x=>x.length-1).sort((a,b)=>a-b);
}

function mat(n,edge){return Array.from({length:n},(_,i)=>Array.from({length:n},(_,j)=>i!==j&&edge(i,j)?1:0));}
const pet=()=>{const V=[];for(let i=0;i<5;i++)for(let j=i+1;j<5;j++)V.push([i,j]);return {A:mat(10,(i,j)=>V[i].every(x=>!V[j].includes(x))),perm:V.map(S=>V.findIndex(T=>S.map(v=>v===0?1:v===1?0:v).every(v=>T.includes(v))))};};
const hosi=()=>{const V=Array.from({length:50},(_,i)=>[Math.floor(i/25),Math.floor(i/5)%5,i%5]);const mod=x=>(x%5+5)%5;
 return {A:mat(50,(i,j)=>{let [s,a,x]=V[i],[t,b,y]=V[j];if(s===t)return a===b&&(mod(x-y)===(s===0?1:2)||mod(y-x)===(s===0?1:2));return s===0?mod(y-x-a*b)===0:mod(x-y-a*b)===0;}),perm:V.map(([s,a,x])=>25*s+5*mod(-a)+x)};};
function F(A){return A.map((R,i)=>A.map((S,j)=>1^(R.reduce((z,x,k)=>z^(x&S[k]),0))));}
function basic(){
 const out=[];
 for(const {A,perm} of [pet(),hosi()]){
  const B=A.map((R,i)=>R.map((_,j)=>R[perm[j]]));
  const eq=(A,B)=>A.every((R,i)=>R.every((v,j)=>v===B[i][j]));
  if(eq(A,B)||!eq(F(A),A)||!eq(F(B),A))throw Error('predecessor');
  out.push([A.length,3*A.flatMap((r,i)=>r.map((x,j)=>B[i][j]>x?1:0)).reduce((a,b)=>a+b)/6]);}
 const edges=[[0,1],[1,2],[2,0],[3,4],[4,5],[5,3],[6,7],[7,8],[8,6],[9,0],[9,3],[9,6],[1,4],[2,7],[5,8]];
 let A=mat(10,(u,v)=>edges.some(([i,j])=>u===i&&v===j||u===j&&v===i)),init=A;
 const p=[];
 for(let i=0;i<4;i++){
  p.push([A.map(r=>r.reduce((a,b)=>a+b,0)),A.map(r=>r.join('')).join('/'),A.flat().join()===init.flat().join()]);
  A=F(A);
 }
 return {out,p};
}

const same=(A,B)=>A.every((R,i)=>R.every((v,j)=>v===B[i][j]));
const dot=(A,B)=>A.flatMap((r,i)=>r.map((x,j)=>x*B[i][j])).reduce((a,b)=>a+b);
function cubeTrace(A){let s=0;for(let a=0;a<A.length;a++)for(let b=0;b<A.length;b++)if(A[a][b])for(let c=0;c<A.length;c++)s+=A[a][b]*A[b][c]*A[c][a];return s;}
function rank2(A){const R=A.map(r=>r.reduce((z,v,i)=>z|(BigInt(v)<<BigInt(i)),0n)),B=[];
 for(let z of R)for(let i=A.length-1;i>=0;i--)if(z>>BigInt(i)&1n){if(B[i])z^=B[i];else{B[i]=z;break;}}return B.filter(Boolean).length;}
function oscillator(){
 const edges=[[0,1],[1,2],[2,0],[3,4],[4,5],[5,3],[6,7],[7,8],[8,6],[9,0],[9,3],[9,6],[1,4],[2,7],[5,8]];
 const A=mat(10,(u,v)=>edges.some(([i,j])=>u===i&&v===j||u===j&&v===i));
 const B=F(A),C=F(B),L=[A,B,C];
 const results=L.map((X,i)=>{const Y=L[(i+1)%3], D=X.map((R,p)=>R.map((x,q)=>x-Y[p][q]));
 if(X.some(r=>r.reduce((a,b)=>a+b,0)!==3))throw Error('cubic');
 return {triangles:cubeTrace(X)/6,swaps:(30-dot(X,Y))/2,skewCubeTrace:cubeTrace(D)};});
 if(!same(F(C),A)||same(A,B)||results.some(t=>t.triangles!==3||t.swaps!==9||t.skewCubeTrace!==54))throw Error('oscillator');
 return {edges,results};
}
function spectralCertificate(){
 const out=[];
 for(const [d,a,b,k,p] of [[3,1,-2,2,0],[7,2,-3,5,3],[57,7,-8,15,5]]){
 const q=d-1,poly=dyn3(q);
 if(p&&fac(poly,p).join()!=='6')throw Error('irreducibility');
 const quad=4*q-3;
 let min2=0,T2=0,limit=Math.floor((d*d+1)*Math.floor(d/2)/3);
 for(let j=1;j*2<=d*d;j++){const u=(-b*d*d-d-(1-2*b)*j)/(a-b),v=d*d-u-2*j;
 if(u<0||v<0||!Number.isInteger(u)||!Number.isInteger(v)||quad*j%2)continue;
 const tri=(d**3+u*a**3+v*b**3+j*(1+3*(q-1)))/6;
 if(tri>limit||!Number.isInteger(tri))continue;
 min2=quad*j/2;T2=tri;break;
 }
 const sum1=-poly[5],sum2=sum1**2-2*poly[4],sum3=sum1**3-3*sum1*poly[4]-3*poly[3];
 const mass=p?2*(sum2-(q*sum1-sum3))*k:18*k;
 out.push({d,min2,T2,period3Swaps:mass/4,period3Triangles:mass/12,irreducibleMod:p,polynomial:poly,cap:limit});
 }
 return out;
}
const r=[mat(5,(i,j)=>[1,4].includes((j-i+5)%5)),pet().A,hosi().A].map(A=>rank2(A));
if(r.join()!=='4,6,22')throw Error('rank');
const spec=spectralCertificate();
if(spec.map(x=>x.min2).join()!=='0,105,3315'||spec.map(x=>x.period3Swaps).join()!=='9,120,3360')throw Error('spectrum');
console.log(JSON.stringify({ranks:r,predecessors:basic().out,oscillator:oscillator(),spectral:spec},null,2));

function skewSum(q){
 const p=dyn3(q),N=[6];
 for(let k=1;k<=6;k++){let z=k*p[6-k];for(let j=1;j<k;j++)z+=p[6-j]*N[k-j];N.push(-z);}
 const t=[-q,1,1],k=Array(7).fill(0);
 for(let i=0;i<3;i++)for(let j=0;j<3;j++)for(let l=0;l<3;l++)k[i+j+l]+=t[i]*t[j]*t[l];
 return k.reduce((a,t,i)=>a+t*N[i],0);
}
if(skewSum(6)!==144||skewSum(56)!==1344)throw Error('skew cubes');
