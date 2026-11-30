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

const C=[[14,60,56,48,33,1],[6,60,56,49,33,1],[26,52,57,50,32,1],[18,36,57,51,34,1]];
const ps=perm(R(7));const ei=(i,j)=>{let a=Math.max(i,j);return a*(a-1)/2+Math.min(i,j);};
const M=A=>R(A.length).reduce((s,j)=>s+R(j).reduce((a,i)=>a+(((A[i]>>j)&1)<<ei(i,j)),0),0);
const bits=(p)=>p.slice(1).reduce((s,v,j)=>s|1<<ei(p[j],v),0);
function flip4(A,P){let T=[...A];for(let i=0;i<4;i++)T=flip(T,P[i],P[(i+1)%4]);return T;}
function ds(A){let z=[];for(let a=0;a<7;a++)for(let b=a+1;b<7;b++)for(let c=a+1;c<7;c++)for(let d=a+1;d<7;d++)if(new Set([a,b,c,d]).size===4&&((A[a]>>b)&1)&&((A[b]>>c)&1)&&((A[c]>>d)&1)&&((A[d]>>a)&1)){let p=[a,b,c,d,a];z.push({p,pairs:bits(p),F:flip4(A,p)});}return z;}
function readers(A,s,t){
 let r=[false,false];for(let p of ps){
 if(!p.slice(1).every((v,j)=>A[p[j]]>>v&1))continue;
 if(bits(p)&(s|t))continue;let i=1<<ei(p[0],p.at(-1));if(i&s)r[0]=true;if(i&t)r[1]=true;
 }return r;
}
function adaptive(A,S,T){
 let r=readers(A,S.pairs,T.pairs);
 let bb=r[0]&&readers(A,0,T.pairs)[1]&&readers(S.F,0,T.pairs)[1];
 let aa=r[1]&&readers(A,S.pairs,0)[0]&&readers(T.F,S.pairs,0)[0];
 return [r,bb,aa];
}
let hits=[];
for(let [i,A] of C.entries())for(let x=0;x<64;x++){let F=add(A,x);if(hp(F)!==121)continue;let z=ds(F);
 for(let [j,s] of z.entries())for(let t of z.slice(j+1))if(!(s.pairs&t.pairs)){
 let h=hp(s.F),k=hp(t.F);if(h+k!==248)continue;
 let W=flip4(s.F,t.p);if(hp(W)!==131)continue;
 hits.push([i,x,M(F),s.p,t.p,h,k,adaptive(F,s,t),[F,s.F,t.F,W].map(U=>hp(del(U,6)))]);
 }}
A.equal(hits.length,4); A(hits.every(z=>z[5]===125&&z[6]===123)); A.equal(hits.filter(z=>z[7][2]).length,2); A.equal(hits.filter(z=>z[7][0].some(Boolean)).length,2); A(hits.every(z=>!z[7][1])); console.log('Four shared-core starts/square pairs; two admit exactly one adaptive reader order.');

function from(n,z){let p=R(n).map(()=>0);for(let i=0;i<n;i++)for(let j=i+1;j<n;j++){if(z>>ei(i,j)&1)p[i]|=1<<j;else p[j]|=1<<i;}return p;}
function boardStats(U){
 let n=U.length,cs=[[],[],[]];
 for(let a=0;a<n;a++){function f(i,k,M){if(k>=3&&k%2&&(U[i]>>a&1))cs[(k-3)/2].push(M);for(let j=a+1;j<n;j++)if(!(M>>j&1)&&(U[i]>>j&1))f(j,k+1,M|1<<j);}f(a,1,1<<a);}
 let D=0;for(let i=0;i<cs[0].length;i++)for(let j=i+1;j<cs[0].length;j++)if(!(cs[0][i]&cs[0][j]))D++;
 return [hp(U),...cs.map(x=>x.length),D];
}
const tab=[623680,1610820,361480,1348620].map(z=>from(7,z));
A.deepEqual(tab.map(boardStats),[[121,12,27,9,6],[123,12,23,10,8],[125,12,28,10,6],[131,12,26,11,8]]);
function path(U,p){return p.slice(1).every((j,i)=>U[p[i]]>>j&1);}
function close(U,p){return U[p.at(-1)]>>p[0]&1;}
const link1=[5,4,3,1,0,6,2], link20=[3,1,6,5,4,2,0],link21=[4,2,5,3,1,0,6];
for(let i=0;i<4;i++){let U=tab[i],link2=i&1?link21:link20;A.equal(hp(U),ps.filter(p=>path(U,p)).length);
 A(path(U,link1)&&path(U,link2));A.equal(close(U,link1),i&1);A.equal(close(U,link2),i>>1);}
let strings=ps.filter(p=>tab.every(U=>path(U,p))&&new Set(tab.map(U=>close(U,p))).size>1).map(p=>p.join('')).sort();
A.deepEqual(strings,['5431062','6205431']);
const E0=from(7,984128),E1=from(7,1918272),O=from(6,1088);
A.deepEqual(boardStats(E0),[105,11,21,8,6]);A.deepEqual(boardStats(E1),[109,11,23,8,6]);
A.equal(M(flip4(E0,[2,6,5,4,2])),1918272);
const L=[0,6,1,3,5,4];
for(let i=0;i<6;i++)for(let j=0;j<6;j++)A.equal((O[i]>>j)&1,(E1[L[i]]>>L[j])&1);
console.log('Exact parity means, odd-cycle ledgers, and 23 -> 105 -> 109 -> 23 relabeling verified.');
