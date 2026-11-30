'use strict';
const A=require('node:assert/strict');
function hp(a){let n=a.length,N=1<<n,d=new Float64Array(N*n);for(let j=0;j<n;j++)d[(1<<j)*n+j]=1;for(let s=1;s<N;s++)for(let t=s;t;t&=t-1){let j=31-Math.clz32(t&-t),x=d[s*n+j];if(x)for(let u=a[j]&~s;u;u&=u-1){let k=31-Math.clz32(u&-u);d[(s|(1<<k))*n+k]+=x;}}let h=0;for(let j=0;j<n;j++)h+=d[(N-1)*n+j];return h;}
function add(A,x){return [...A.map((z,i)=>z|((x>>i&1)?0:1<<A.length)),x];}
function six(){const es=[];for(let i=0;i<6;i++)for(let j=i+2;j<6;j++)es.push([i,j]);let data=[];
 for(let m=0;m<1024;m++){let A=[2,4,8,16,32,0];for(let k=0;k<es.length;k++){let [i,j]=es[k];if(m>>k&1)A[j]|=1<<i;else A[i]|=1<<j;}
 if(hp(A)!==23)continue;let a=[];for(let x=0;x<64;x++)a.push(hp(add(A,x)));data.push({m,A,a});}return data;}
function flip(A,i,j){let T=[...A];T[i]^=1<<j;T[j]^=1<<i;return T;}function nbr(A){let z=[];for(let i=0;i<A.length;i++)for(let j=i+1;j<A.length;j++){let B=flip(A,i,j);z.push({e:[i,j],B,h:hp(B)});}return z;}
function del(A,k){let S=Array.from({length:A.length},(_,i)=>i).filter(i=>i!==k);return S.map(i=>S.reduce((x,j,p)=>x|((A[i]>>j&1)<<p),0))}
const R=n=>Array.from({length:n},(_,i)=>i);
const perm=a=>a.length?a.flatMap((x,i)=>perm(a.filter((_,j)=>i!==j)).map(p=>[x,...p])):[[]];
function framed(n,m){
 let A=R(n).map(i=>i+1<n?1<<(i+1):0),k=0;
 for(let i=0;i<n;i++)for(let j=i+2;j<n;j++,k++){if(m>>k&1)A[j]|=1<<i;else A[i]|=1<<j;}
 return A;
}

function ord(A,B){return [...A.map(r=>r|((1<<(A.length+B.length))-(1<<A.length))),...B.map(r=>r<<A.length)];}
function strong(a){let n=a.length;for(let i=0;i<n;i++){let s=1<<i;while(1){let z=s;for(let j=0;j<n;j++)if(s>>j&1)z|=a[j];if(z===s)break;s=z;}if(s!==(1<<n)-1)return false;}return true;}
function pack(A){let z=0,k=0;for(let i=0;i<A.length;i++)for(let j=i+2;j<A.length;j++,k++)z|=((A[j]>>i)&1)<<k;return z;}
function maskFor(A,P){let z=0,k=0;for(let i=0;i<P.length;i++)for(let j=i+2;j<P.length;j++,k++)z|=((A[P[j]]>>P[i])&1)<<k;return z;}
function words(a,fn,one=false){let p=[],n=a.length;function go(x,S){
 if(S===0){fn(p);return one;}for(let y=0;y<n;y++)if((S>>y&1)&&(x<0||a[x]>>y&1)){p.push(y);if(go(y,S^(1<<y)))return true;p.pop();}return false;}
 go(-1,(1<<n)-1);}
let a104=new Map(),recs=[],idMap={};const cap=51;
for(let n=6;n<=7;n++){
 let ids=new Int32Array(1<<((n-1)*(n-2)/2));ids.fill(-1);idMap[n]=ids;
 for(let b=0;b<ids.length;b++)if(ids[b]<0){
  let A=framed(n,b),h=hp(A);if(h<23||h>cap)continue;let id=recs.length;words(A,P=>{ids[maskFor(A,P)]=id;});
  recs.push({A,n,b,h,id,min:R(n).every(i=>hp(del(A,i))<23),str:strong(A)});
 }}
function find(A){let id=-1,p=null;words(A,P=>{id=idMap[A.length][maskFor(A,P)];p=[...P];},true);return [id,p];}
for(let v of recs){let z=[];for(let y of nbr(v.A)){let [j,p]=find(y.B);if(j>=0)z.push([j,y.e,p]);}
 if(v.n===7)for(let a=0;a<7;a++){let [j,p]=find(del(v.A,a));if(j>=0)z.push([j,[a],p]);}
 v.es=z;
}

function back(target,good){
 let seen=new Set(target),Q=[...seen],p=new Map();
 let incoming=recs.map(()=>[]);
 for(let u of recs)for(let e of u.es)if(good(u,recs[e[0]]))incoming[e[0]].push([u.id,e]);
 for(let w of Q)for(let [v,e] of incoming[w])if(!seen.has(v)){seen.add(v);p.set(v,e);Q.push(v);}
 return [seen,p];
}
let exactSeed=[14,60,56,48,33,1],seed=find(exactSeed)[0];
let [seen,policy]=back([seed],()=>true);
let mins=recs.filter(v=>v.min);
// Independently inspect every framed order <=7 even above the retained cap.
for(let n=1;n<=7;n++)for(let m=0;m<(1<<((n-1)*(n-2)/2));m++){
 let T=framed(n,m);if(hp(T)<23)continue;
 if(R(n).every(i=>hp(del(T,i))<23)){let id=find(T)[0];A(id>=0&&seen.has(id));}
}
console.log('Small-core sublevel network:',recs.length,'classes; all',mins.length,'minimal cores reach the same designated seed.');
let [mono]=back(recs.filter(v=>v.h===23).map(v=>v.id),(u,v)=>u.h>=v.h);
let hs=recs.filter(v=>v.h===35);A.equal(hs.length,2);for(let t of hs)A(!mono.has(t.id));
for(let h=25;h<=49;h+=2)if(h!==35)A(recs.some(t=>t.h===h&&mono.has(t.id)));
console.log('35: both strong cores fail monotone return; all other odd 25..49 have a monotone witness.');
const C3=[2,4,1],D5=[6,12,8,1],S5=framed(5,5);
A.equal(hp(D5),5);A.equal(hp(S5),9);
let F=new Map();
for(let m=0;m<1024;m++){
 let B=R(5).map(()=>0),k=0;
 for(let i=0;i<5;i++)for(let j=i+1;j<5;j++,k++){if(m>>k&1)B[i]|=1<<j;else B[j]|=1<<i;}
 if(strong(B))F.set(B.join(),B);
}
let q=[S5],done=new Set([S5.join()]);
for(let B of q)for(let w of nbr(B)){
 let k=w.B.join();if(F.has(k)&&!done.has(k)){done.add(k);q.push(w.B);}
}
A.equal(F.size,544);A.equal(done.size,544);A(q.every(x=>hp(x)>=9&&hp(x)<=15));
let X=ord(D5,D5),J=[hp(X)];X=flip(X,0,2);J.push(hp(X));X=flip(X,0,4);J.push(hp(X));X=del(X,2);J.push(hp(X));
A.deepEqual(J,[25,25,49,29]);A(seen.has(find(X)[0]));
let Y=ord(C3,S5);let K=[hp(Y)];Y=flip(Y,0,4);K.push(hp(Y));Y=del(Y,2);K.push(hp(Y));
A.deepEqual(K,[27,51,27]);A(seen.has(find(Y)[0]));
const Z=ord(ord(C3,C3),C3),Zd=flip(Z,0,3),Ze=del(Zd,2);
A.deepEqual([Z,Zd,Ze].map(hp),[27,51,27]);
A.equal(hp(flip(ord(C3,C3),0,3)),17);
let F5=R(5).reduce((v,x,i)=>v+(strong(del(flip(ord(C3,C3),0,3),i))?1:0),0);A(F5>0);
A.equal(hp(del(flip(ord(C3,C3),0,3),2)),9);A(strong(del(flip(ord(C3,C3),0,3),2)));
console.log('Fixed connectors:',J.join('→'),K.join('→'),'and triple 27→51→27.');
