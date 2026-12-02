'use strict';

function data(R){
 const n=R.length,N=1<<n,H=new Int32Array(N),E=new Int32Array(N*n),S=new Int32Array(N*n);
 H[0]=1;
 for(let i=0;i<n;i++)E[(1<<i)*n+i]=S[(1<<i)*n+i]=1;
 for(let b=1;b<N;b++)for(let i=0;i<n;i++){
  let c=E[b*n+i],d=S[b*n+i];H[b]+=c;
  if(c)for(let a=R[i]&~b;a;a&=a-1){let j=31-Math.clz32(a&-a);E[(b|1<<j)*n+j]+=c;}
  if(d)for(let a=(N-1)&~(R[i]|b);a;a&=a-1){let j=31-Math.clz32(a&-a);S[(b|1<<j)*n+j]+=d;}
 }
 const prof=R.map((_,u)=>{let t=0;for(let b=1;b<N;b++)t+=S[b*n+u]*H[N-1-b];return [H[N-1],t,E[(N-1)*n+u]];});
 return {h:H[N-1],prof};
}
function board(n,code){
 const R=Array(n).fill(0);for(let i=0;i<n;i++)for(let j=i+1;j<n;j++,code>>>=1)if(code&1)R[i]|=1<<j;else R[j]|=1<<i;return R;
}
const op=R=>R.map((_,i)=>R.reduce((v,row,j)=>v|((row>>i&1)<<j),0));
function join(A,B){const m=A.length;return A.map(r=>r|(((1<<B.length)-1)<<m)).concat(B.map(r=>r<<m));}
function flip(R,u,v){const a=R.slice();a[u]^=1<<v;a[v]^=1<<u;return a;}

const check=(b,m)=>{if(!b)throw Error(m);};
const A=[16,1,3,7,14],C=flip(A,2,4);
check(data(A).prof[0].join()==='9,9,1'&&data(C).prof[0].join()==='9,9,3','fixed counterflow with changed endpoint');
function lineApex(k,win,both){
 const R=Array(k+1).fill(0);
 for(let i=0;i<k;i++){
  for(let j=i+1;j<k;j++)R[i]|=1<<j;
  if(win>>(k-1-i)&1)R[k]|=1<<i;
  if(both||!(win>>(k-1-i)&1))R[i]|=1<<k;
 }
 return R;
}
function F(u){let f=0;for(;u;u>>=1)if(!(u&1)){const v=u>>1;f+=v+(v&1);}return f;}
function endpoint(s){
 let k=Math.max(1,s.toString(2).length),n=k+2;
 // D is the transitive chain with exceptional arc (n-1)->0.
 let R=board(n,2**(n*(n-1)/2)-1);
 // This code only uses n<=8. In the proof construct the forward arcs directly.
 R=flip(R,0,n-1);
 R.push(0);
 for(let i=0;i<n;i++){
  const bit=i===n-1?0:(i>=1&&i<=n-3?n-2-i:-1);
  if(bit>=0&&(s>>bit&1))R[n]|=1<<i;else R[i]|=1<<n;
 }
 return [R,n];
}
for(let k=1;k<=7;k++)for(let u=0;u<2**k;u++){
 check(data(lineApex(k,u,true)).h===1+u,'binary digraph count');
 check(data(lineApex(k,u,false)).h===1+F(u),'tournament normalization');
}
for(let s=0;s<32;s++){
 const [B,v]=endpoint(s),[b,t,r]=data(op(B)).prof[v];check(r===s,'exact endpoint encoder');
 const P=join(A,B);
 const zero=flip(P,2,4);check(data(P).h===data(zero).h,'inactive switch');
 const on=flip(P,0,v+5),on2=flip(on,2,4);
 check(data(on).h===9*(b+t)-s&&data(on2).h===9*(b+t)-3*s,'pure subtraction after activating contact');
 if([7,21].includes(s))console.log(JSON.stringify({s,base:data(P).h,activated:data(on).h,after:data(on2).h}));
}
for(const [u,v,w] of [[A,A,161],[A,C,159],[C,A,159],[C,C,153]]){
 check(data(flip(join(u,op(v)),0,5)).h===w,'rank-one square');
}
