'use strict';
function count(R){
 const n=R.length,M=1<<n,E=new Int32Array(M*n);
 for(let i=0;i<n;i++)E[(1<<i)*n+i]=1;
 let h=0;for(let m=1;m<M;m++)for(let i=0;i<n;i++){const c=E[m*n+i];if(!c)continue;
 if(m===M-1)h+=c;
 for(let f=R[i]&~m;f;f&=f-1){const j=31-Math.clz32(f&-f);E[(m|1<<j)*n+j]+=c;}
 }return h;
}
function board(n,code){const rows=Array(n).fill(0);for(let i=0;i<n;i++)for(let j=i+1;j<n;j++,code>>=1)if(code&1)rows[i]|=1<<j;else rows[j]|=1<<i;return rows;}


const ck=(p,m)=>{if(!p)throw Error(m);};
function addSink(A){return A.map(r=>r|(1<<A.length)).concat([0]);}
function flip(A,u,v){const Z=A.slice();Z[u]^=1<<v;Z[v]^=1<<u;return Z;}
function pathsOn(A,U){if(!U.length)return 1;return count(U.map(i=>U.reduce((r,j,k)=>r|((A[i]>>j&1)<<k),0)));}
function q2(A){let v=0;for(let m=0;m<1<<A.length;m++){
 const X=[],Y=[];for(let i=0;i<A.length;i++)(m>>i&1?X:Y).push(i);
 v+=pathsOn(A,X)*pathsOn(A,Y);
 }return v;}
function join(A,B){return A.map(x=>x|(((1<<B.length)-1)<<A.length)).concat(B.map(x=>x<<A.length));}
function L(A,u){let z=0,n=A.length;for(let m=0;m<1<<n;m++)if(m>>u&1){
 const P=[],W=[];for(let i=0;i<n;i++)(m>>i&1?W:P).push(i);
 const R=W.map(i=>W.reduce((r,j,k)=>r|((A[i]>>j&1)<<k),0));
 const all=(1<<W.length)-1;
 function walk(v,b){if(!b)return 1;let x=0;for(let j=0;j<W.length;j++)if((b>>j&1)&&(R[v]>>j&1))x+=walk(j,b^(1<<j));return x;}
 z+=pathsOn(A,P)*walk(W.indexOf(u),all^(1<<W.indexOf(u)));
 }return z;}
function outer(A){const n=A.length;
 return [(1<<(n+2))-2,...A.map(r=>(r<<1)|(1<<(n+1))),0];}
for(const A of [[2,4,1],[8,1,3,6],[16,1,3,7,14]]){
 const u=A.findIndex((_,i)=>L(A,i)%2);ck(u>=0,'odd marked capacity');
 for(const E of [[0],[2,0],[2,4,1]]){
  const B=addSink(join(A,E));
  ck(count(flip(B,u,B.length-1))-count(B)===L(A,u)*q2(E),'extension collar with same base for transitive padding');
 }
}
const gaps4=new Set;
for(let n=2;n<=5;n++)for(let b=0;b<2**(n*(n-1)/2);b++){
 const A=board(n,b),sink=addSink(A),h=count(A),m=q2(A),g=A.map((_,u)=>count(flip(sink,u,n))-h);
 ck(count(sink)===h&&g.every(x=>x>=0)&&g.reduce((a,b)=>a+b,0)===m-2*h,'one-cap trace');
 ck(g.filter(x=>x%4===2).length%2===1,'odd number of 2 mod 4 contacts');
 const T=outer(A);
 ck(count(T)===h&&count(flip(T,0,n+1))===h+m,'two-cap return');
 if(n===4)gaps4.add(m);
}
ck([...gaps4].sort((a,b)=>a-b).join()==='16,24,32','outer 24/26 classification');
const C=[248,241,243,246,128,16,48,96];
ck(count(C)===25&&count(flip(C,0,7))===49,'49 down to 25 by one arc');
const K=[16,1,3,7,14],B=(()=>{const n=6,R=Array(n+1).fill(0);for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)R[i]|=1<<j;
 R[0]^=1<<(n-1);R[n-1]|=1;
 for(let i=0;i<n;i++){
  const pos=i===n-1?0:(i>=1&&i<=n-3?n-2-i:-1);
  if(pos>=0&&(13>>pos&1))R[n]|=1<<i;else R[i]|=1<<n;
 }
 return R;})();
const J=K.map(r=>r|(((1<<B.length)-1)<<K.length)).concat(B.map(r=>r<<K.length));
const top=flip(J,0,K.length+B.length-1),low=flip(top,2,4);
ck(count(top)-count(low)===26,'literal gap 26');
function F(u){let z=1n;for(;u;u>>=1n)if(!(u&1n)){let v=u>>1n;z+=v+(v&1n);}return z;}
for(let b of [24n,25n,26n]){
 const e=(1n<<36n)+1n,h=F(b-1n)*F(e-1n),upper=h+b*e-((b&1n)&&(e&1n)?1n:0n);
 console.log(JSON.stringify([b,F(b-1n),h,upper].map(String)));
}
console.log(JSON.stringify({gap26:[count(top),count(low)]}));
