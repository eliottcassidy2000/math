"use strict";
function h(R) {
 const n=R.length, M=1<<n, d=new Uint32Array(M*n);
 for(let i=0;i<n;i++)d[(1<<i)*n+i]=1;
 for(let m=1;m<M;m++)for(let i=0;i<n;i++)if(d[m*n+i])
 for(let s=R[i]&~m;s;s&=s-1){let b=s&-s,j=31-Math.clz32(b);d[(m|b)*n+j]+=d[m*n+i];}
 return d.slice((M-1)*n).reduce((a,b)=>a+b,0);
}
function* perms(a){if(!a.length){yield [];return;}for(let i=0;i<a.length;i++)for(let b of perms(a.filter((_,j)=>j!==i)))yield[a[i],...b];}
function key(A,p){let k=0;for(let i=0;i<p.length;i++)for(let j=i+1;j<p.length;j++)k=2*k+(A[p[i]]>>p[j]&1);return k;}
function reflect(A){let n=A.length,R=Array(n).fill(0);for(let i=0;i<n;i++)for(let j=0;j<n;j++)if(i!==j&&A[n-1-j]>>(n-1-i)&1)R[i]|=1<<j;return R;}
function converse(A){let n=A.length;return A.map((r,i)=>((1<<n)-1)^r^(1<<i));}
function degree(A){return A.map(x=>x.toString(2).replace(/0/g,"").length);}
function rem(A,v){let p=A.map((_,i)=>i).filter(i=>i!==v);return p.map(i=>p.reduce((z,j,k)=>z|((A[i]>>j&1)<<k),0));}
function cycleMasks(A,L){let out=[];for(let m=1;m<(1<<A.length);m++){let p=A.map((_,i)=>i).filter(i=>m>>i&1);if(p.length!==L)continue;
for(let a of perms(p.slice(1))){let w=[p[0],...a];if(w.every((x,i)=>A[x]>>w[(i+1)%L]&1))out.push(m);}}return out;}
function isStrong(A){let n=A.length;for(let test of [A,converse(A)]){let R=1;
for(let j=0;j<n;j++)for(let i=0;i<n;i++)if(R>>i&1)R|=test[i];if(R!==(1<<n)-1)return false;}return true;}

function check(x){if(!x)throw Error("check failed");}
function eq(a,b){check(JSON.stringify(a)===JSON.stringify(b));}
function inspect(A){
 const n=A.length,V=[...Array(n).keys()],P=[...perms(V)],id=key(A,V),op=key(converse(A),V);
 const G=P.filter(p=>key(A,p)===id),anti=P.filter(p=>key(A,p)===op&&p.every((q,i)=>p[q]===i)),alpha=anti[0];
 const C=G.filter(g=>g.every((v,i)=>g[alpha[i]]===alpha[v]));
 const paths=P.filter(p=>p.slice(0,-1).every((v,i)=>A[v]>>p[i+1]&1)),pathKey=p=>p.join(",");
 const norm=p=>p.map(v=>p.reduce((r,w,i)=>r|((A[v]>>w&1)<<i),0));
 const fixed=paths.filter(p=>p.every((v,i)=>v===alpha[p[n-1-i]]));
 const tilings=new Map();
 for(const p of paths){const b=norm(p);tilings.set(key(b,V),b);}
 const tset=[...tilings.values()],fr=tset.filter(T=>T.every((r,i)=>r===reflect(T)[i]));
 check(fr.length*C.length===fixed.length);
 if(G.length===1){
  const map=new Map(paths.map((p,i)=>[pathKey(p),i]));
  const tau=paths.map(p=>map.get(pathKey(p.slice().reverse().map(q=>alpha[q]))));
  const rho=paths.map((p,i)=>A[p[n-1]]>>p[0]&1?map.get(pathKey(p.slice(1).concat(p[0]))):i);
  check(tau.every((x,i)=>tau[rho[x]]===rho.indexOf(i)));
  check(rho.some((x,i)=>x!==i));
 }
 return [paths.length,G.length,C.length,fixed.length,fr.length,tset.filter(T=>T[n-1]&1).length];
}
const boards=[
 [6,4,8,19,7],[2,4,9,19,7],[10,4,9,18,7],[22,44,88,49,98,69,11]
];
const read=boards.map(inspect);
eq(read,[[9,1,1,1,1,5],[9,1,1,3,3,5],[13,1,1,3,3,10],[189,21,3,9,3,8]]);
const primeResults=[];
for(const p of [11,37]){
 const mod=x=>(x%p+p)%p,V=[...Array(p).keys()],sq=new Set(V.map(x=>mod(x*x)));
 let pts=1;for(const x of V){let a=mod(x*x*x-x);pts+=a===0?1:sq.has(a)?2:0;}
 const rs=V.filter(x=>mod(3*x**4-6*x*x-1)===0).map(x=>[x,mod(x*x*x-x),sq.has(mod(x*x*x-x))]);
 const a=p+1-pts;
 if(p===11)eq([pts,a,rs],[12,0,[[4,5,true],[7,6,false]]]);
 if(p===37)eq([pts,a,rs],[40,-2,[[14,29,false],[18,5,false],[19,32,false],[23,8,false]]]);
 primeResults.push({p,pts,a,rs});
}
console.log({read,primeResults});
