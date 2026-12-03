'use strict';

const assert=(x,m)=>{if(!x)throw Error(m)};
const idx=b=>31-Math.clz32(b);
function H(adj){
 const n=adj.length,N=1<<n,F=N-1, A=new Uint32Array(N*n);
 for(let i=0;i<n;i++)A[(1<<i)*n+i]=1;
 for(let m=1;m<F;m++){
  for(let x=m;x;){const p=x&-x;x^=p;const u=idx(p),a=A[m*n+u];if(!a)continue;
   for(let y=adj[u]&~m;y;){const q=y&-y;y^=q;A[(m|q)*n+idx(q)]+=a;}
  }
 }
 let h=0;for(let i=0;i<n;i++)h+=A[F*n+i];return h;
}
function frame(n,k){
 const a=Array(n).fill(0);for(let i=0;i<n;i++)for(let j=i+1;j<n;j++){
 if(j===i+1 || !(k&1))a[i]|=1<<j;else a[j]|=1<<i;
 if(j!==i+1)k>>=1;
 }
 return a;
}
function select(M,ord){
 return ord.map((u,i)=>ord.reduce((m,v,j)=>m|(((u===v?i<j:!!(M[u]&(1<<v)))?1:0)<<j),0));
}
function ext(M,msk){
const a=M.slice(),n=M.length;a.push(msk);for(let u=0;u<n;u++)if(!(msk&(1<<u)))a[u]|=1<<n;return a;
}
const range=n=>Array.from({length:n},(_,i)=>i);

function run(P,S,k=1){
 const w=[...P,...Array(k).fill(3),...S],n=w.length,a=Array(n+2).fill(0);
 for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)a[i]|=1<<j;
 for(let i=0;i<n;i++)for(let b=0;b<2;b++)if(w[i]&(1<<b))a[n+b]|=1<<i;else a[i]|=1<<(n+b);
 a[n]|=1<<(n+1);
 const h=H(select(a,range(n+2).filter(i=>i!==n))),u=H(a);
 return [h,u,u-7*h];
}
function J(w){let z=0;for(let m=1;m<(1<<w.length)-1;m++){
 const A=w.filter((_,i)=>m&(1<<i)),B=w.filter((_,i)=>!(m&(1<<i)));
 if(A.at(-1)===1&&B[0]===1)z++;
}return z;}
const P=[3,0,1,2,1,0],T=[1,2,2,0,1];

for(let n=0;n<=4;n++)for(let m=0;m<(1<<n);m++)for(let k=1;k<=2;k++){
 const s=range(n).map(i=>m&(1<<i)?1:3),X=(1<<k)*m,j=J(s);
 assert(String(run(P,s,k))===String([33+37*X-j,231+259*X-31*j,-24*j]),"prefix 301210");
 assert(String(run(T,s,k))===String([11+13*X-j,81+91*X-9*j,4-2*j]),"prefix 12201");
}
console.log("validated both tails and the exact zero policy on every suffix through length four");
