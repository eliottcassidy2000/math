function par(x){let a=0;while(x){x&=x-1;a^=1;}return a;}
function rk(R){let B=[];for(let r of R)while(r){let i=31-Math.clz32(r);if(!B[i]){B[i]=r;break;}r^=B[i];}return B.filter(Boolean).length;}
function span(U){let S=[0];for(let x of U)S=S.concat(S.map(y=>x^y));return S;}
function mat(n,b,alt){let A=Array(n).fill(0),p=0;for(let i=0;i<n;i++)for(let j=i+Number(alt);j<n;j++)if(b>>p++&1){A[i]|=1<<j;A[j]|=1<<i;}return A;}
function mv(A,x){return A.reduce((z,r,i)=>z|(par(r&x)<<i),0);}
function verify(M,U){
 const n=M.length,t=U.length;
 const diag=M.reduce((z,x,i)=>z|(x&(1<<i)),0),allow=span(U).includes(diag);
 const W=[];let sz=0;
 for(let x=0;x<1<<n;x++)if(!mv(U,x)){if(rk([...W,x])>W.length)W.push(x);if(!mv(M,x))sz++;}
 const s=Math.log2(sz),k=W.length-rk(W.map(x=>mv(W,mv(M,x)))),m=t-k+s;
 const got=new Map(),want=new Map();
 for(let e=0;e<1<<(t*(t+1)/2);e++){
  const K=mat(t,e,false);
  const B=M.map((row,i)=>row^M.reduce((z,_,j)=>z|(par(mv(U,1<<i)&mv(K,mv(U,1<<j)))<<j),0));
  if(B.some((x,i)=>x>>i&1))continue;
  const d=n-rk(B);got.set(d,(got.get(d)||0)+1);
 }
 if(allow)for(let e=0;e<1<<(m*(m-1)/2);e++){
  const d=s+m-rk(mat(m,e,true));want.set(d,(want.get(d)||0)+2**((t*(t-1)-m*(m-1))/2));
 }
 const row=x=>JSON.stringify([...x].sort((a,b)=>a[0]-b[0]));
 if(row(got)!==row(want))throw Error("wrong contact spectrum");
}
let seed=99914;function gen(m){seed=(Math.imul(seed,1664525)+1013904223)>>>0;return (seed>>>9)%m;}
let count=0;
for(let n=1;n<=5;n++)for(let i=0;i<125;i++){
 const M=mat(n,gen(1<<(n*(n+1)/2)),false),t=gen(n+1),U=[];
 while(U.length<t){let x=gen(1<<n);if(rk([...U,x])>U.length)U.push(x);}
 verify(M,U);count++;
}
console.log(count);
