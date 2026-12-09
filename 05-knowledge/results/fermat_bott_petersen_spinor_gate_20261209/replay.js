'use strict';
const assert=require('node:assert/strict');
const mod=(a,n)=>(a%n+n)%n;
const abs=a=>a<0n?-a:a;
function gcd(a,b){a=abs(a);b=abs(b);while(b)[a,b]=[b,a%b];return a;}
function pow(a,n,p){let b=1n;for(a=mod(a,p);n;n>>=1n,a=a*a%p)if(n&1n)b=b*a%p;return b;}
function inv(a,n){let b=n,s=1n,t=0n;a=mod(a,n);while(b){const q=a/b;[a,b]=[b,a-q*b];[s,t]=[t,s-q*t];}assert.equal(a,1n);return mod(s,n);}
function sqrt(a,p){
 let Q=p-1n,S=0;while(!(Q&1n)){Q>>=1n;S++;}
 let z=2n;while(pow(z,(p-1n)/2n,p)!==p-1n)z++;
 let c=pow(z,Q,p),t=pow(a,Q,p),r=pow(a,(Q+1n)/2n,p),m=S;
 while(t!==1n){let i=1,x=t*t%p;while(i<m&&x!==1n){i++;x=x*x%p;}assert(i<m);const b=pow(c,1n<<BigInt(m-i-1),p);r=r*b%p;c=b*b%p;t=t*c%p;m=i;}
 assert.equal(r*r%p,mod(a,p));return r;
}
const I=[1n,0n,0n,1n];
const X3=[0n,-1n,1n,-1n];
function mat(A,B,n){
 const [a,b,c,d]=A,[e,f,g,h]=B;return [a*e+b*g,a*f+b*h,c*e+d*g,c*f+d*h].map(x=>mod(x,n));
}
function mp(A,k,n){let B=I;while(k){if(k&1)B=mat(B,A,n);A=mat(A,A,n);k>>=1;}return B;}
const det=([a,b,c,d],n)=>mod(a*d-b*c,n);
const scalar=([a,b,c,d],n)=>gcd(gcd(gcd(n,b),c),a-d);
function crt(x,p,y,q){return mod(x+p*mod((y-x)*inv(p,q),q),p*q);}
const crtM=(A,p,B,q)=>A.map((a,i)=>crt(a,p,B[i],q));
function icosa(root,p){
 const h=inv(2n,p),phi=mod((1n+sqrt(5n,p))*h,p),f=inv(phi,p);
 const A=[root,0n,0n,-root].map(x=>mod(x,p));
 const B=[1n+phi*root,f,-f,1n-phi*root].map(x=>mod(x*h,p));
 const C=mat(A,B,p);
 assert.equal(det(A,p),1n);assert.equal(det(B,p),1n);
 for(const [Z,k] of [[A,2],[B,3],[C,5]]){assert.equal(scalar(Z,p),1n);assert.equal(scalar(mp(Z,k,p),p),p);}
 return {A,B,C,phi};
}
const norm=([x,y])=>x*x+y*y, conj=([x,y])=>[x,-y],mul=([a,b],[c,d])=>[a*c-b*d,a*d+b*c];
const rnd=(a,n)=>a<0n?-rnd(-a,n):(2n*a+n)/(2n*n);
function gg(a,b){while(norm(b)){const n=norm(b),q=mul(a,conj(b)).map(x=>rnd(x,n)),g=mul(q,b);[a,b]=[b,a.map((x,k)=>x-g[k])];}return a;}
function flip(D,x,N){
 const z=[x,1n],g=gg([D,0n],z),gbar=conj(g);
 assert.equal(norm(g),D);
 const out=mul(mul(z,gbar),gbar);
 assert(out.every(a=>a%D===0n));const a=out.map(t=>abs(t/D)).sort((x,y)=>x<y?-1:1);
 assert.equal(norm(a),N);assert.equal(gcd(...a),1n);assert(!a.includes(1n));return a;
}
function branch(m,n){
 const w=[];
 while(m!==2n||n!==1n){
  if(m>3n*n){const j=(m-n-1n)/(2n*n);w.push(["R",j]);m-=2n*n*j;}
  else if(m>2n*n){w.push(["M",1n]);[m,n]=[n,m-2n*n];}
  else{const d=m-n,k=(n-1n)/d;assert(k>0n);w.push(["L",k]);m-=k*d;n-=k*d;}
 }
 return w.reverse();
}
function verifyPath(m,n,w){
 let a=2n,b=1n;
 for(const [c,k] of w){
  if(c==="R")a+=2n*k*b;
  else if(c==="L"){const d=a-b;a+=k*d;b+=k*d;}
  else for(let j=0n;j<k;j++)[a,b]=[2n*a+b,a];
 }
 assert.equal(a,m);assert.equal(b,n);
}
function run(j,p,q){
 const x=1n<<(1n<<BigInt(j-1)),N=x*x+1n;assert.equal(N,p*q);
 assert([1n,4n].includes(p%5n));assert([2n,3n].includes(q%5n));
 assert(![1n,14n].includes(p%15n));assert(![1n,14n].includes(q%15n));
 const {A,B,C,phi}=icosa(x%p,p);
 const U=crtM(A,p,I,q),V=crtM(B,p,I,q);
 assert.equal(scalar(U,N),q);assert.equal(scalar(V,N),q);
 const T=crtM(C,p,X3,q);
 assert.equal(scalar(mp(T,15,N),N),N);
 assert.equal(scalar(mp(T,3,N),N),q);const D=scalar(mp(T,5,N),N);assert.equal(D,p);
 const [a,b]=flip(D,x,N),w=branch(b,a);verifyPath(b,a,w);
 const tri=[b*b-a*a,2n*a*b,N];assert.equal(tri[0]**2n+tri[1]**2n,N*N);
 assert.equal(tri[0]%15n,0n);
 const E=a%2n===0n?a:b;assert.equal(E%4n,0n);assert(E%5n===1n||E%5n===4n);
 return {j,active5:String(D),phi:String(phi),order15:T.map(String),spinors:[a,b].map(String),triangle:tri.map(String),Berggren:w.map(([s,k])=>s+String(k)).join(" ")};
}

function normMat(A,p){const v=A.find(x=>mod(x,p)!==0n);return A.map(x=>mod(x*inv(v,p),p));}
function group(p, X){
 const {A,B}=icosa(X%p,p), norm=a=>normMat(a,p), key=a=>a.join(":");
 const G=[I],seen=new Set([key(I)]);
 for(const u of G)for(const v of [A,B]){
  const w=norm(mat(u,v,p)),k=key(w);
  if(!seen.has(k)){seen.add(k);G.push(w);}
 }
 assert.equal(G.length,60);
 const V=G.slice(1).filter(x=>scalar(mp(x,2,p),p)===p);
 assert.equal(V.length,15);
 const palettes=[],visited=new Set();
 for(const z of V)if(!visited.has(key(z))){
  const P=V.filter(w=>key(norm(mat(z,w,p)))===key(norm(mat(w,z,p))));
  assert.equal(P.length,3);
  palettes.push(P);for(const w of P)visited.add(key(w));
 }
 assert.equal(palettes.length,5);
 let paired=0;
 for(const x of V){
  const perm=palettes.map(P=>{
   const Q=G.find(a=>key(norm(mat(x,a,p)))===key(I));assert(Q);
   const Y=norm(mat(mat(x,P[0],p),Q,p));
   return palettes.findIndex(R=>R.some(z=>key(z)===key(Y)));
  });
  assert.equal(new Set(perm).size,5);
  const e=perm.map((z,i)=>i<z?[i,z]:null).filter(Boolean);
  assert.equal(e.length,2);paired++;
 }
 return {size:G.length,colors:palettes.length,each:3,paired};
}
function wheel(j,cap){
 const F=1n+(1n<<(1n<<BigInt(j))),step=1n<<BigInt(j+2);
 for(let k=1n;k<=cap;k++){const p=k*step+1n;if(F%p===0n)return {F,p,q:F/p,k};}
 throw Error("no wheel divisor in budget");
}
const a=wheel(5,5n),b=wheel(6,1071n);
assert.equal(a.p,641n);assert.equal(b.p,274177n);
const records=[run(5,a.p,a.q),run(6,b.q,b.p)];
assert.equal(records[0].spinors.join(","),"20449,62264");
assert.equal(records[1].spinors.join(","),"1438793759,4046803256");
console.log({wheel:[String(a.k),String(b.k)],records,Petersen:group(a.p,65536n)});
