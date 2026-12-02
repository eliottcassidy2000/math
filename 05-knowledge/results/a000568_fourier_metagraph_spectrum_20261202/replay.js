'use strict';
const ok=(p,s)=>{if(!p)throw Error(s);};
const gcd=(a,b)=>b?gcd(b,a%b):a;
const fact=n=>{let v=1n;for(let i=2;i<=n;i++)v*=BigInt(i);return v;};
function* partitions(n,m=1,acc=[]){if(!n){yield acc;return;}for(let i=m;i<=n;i++)yield* partitions(n-i,i,[...acc,i]);}
function spectrum(n){
 const N=n*(n-1)/2,den=fact(n),t=Array(N+1).fill(0n);
 for(const p of partitions(n)){
  let z=1n;const mult=new Map();
  for(const x of p){z*=BigInt(x);mult.set(x,(mult.get(x)||0)+1);}
  for(const x of mult.values())z*=fact(x);
  const f=Array(N+1).fill(0n);f[0]=den/z;let deg=0;
  const add=(l,sign)=>{for(let k=deg;k>=0;k--)f[k+l]+=sign*f[k];deg+=l;};
  for(let i=0;i<p.length;i++){
   const a=p[i];for(let k=0;k<Math.floor((a-1)/2);k++)add(a,1n);
   if(a%2===0)add(a/2,-1n);
   for(let j=0;j<i;j++){const b=p[j],c=gcd(a,b);for(let k=0;k<c;k++)add(a*b/c,1n);}
  }
  for(let i=0;i<=N;i++)t[i]+=f[i];
 }
 return t.map(x=>{ok(x%den===0n&&x>=0n,'integral nonnegative coefficient');return x/den;});
}
function* perms(a){if(!a.length){yield [];return;}for(let i=0;i<a.length;i++)for(const p of perms(a.filter((_,j)=>i!==j)))yield[a[i],...p];}
function brute(n,t){
 const E=[];for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)E.push([i,j]);
 const N=E.length, M=1<<N, graphs=Array(N+1).fill(0n),o=new Int32Array(M);
 const P=[...perms(Array.from({length:n},(_,i)=>i))].map(p=>E.map(([i,j])=>[E.findIndex(([x,y])=>x===Math.min(p[i],p[j])&&y===Math.max(p[i],p[j])),p[i]>p[j]]));
 const pop=x=>{let s=0;for(;x;x&=x-1)s++;return s;};
 for(let x=0;x<M;x++){
  let can=x, gcan=x, even=true;
  for(const p of P){
   let g=0,tr=0,rev=0;
   for(let k=0;k<N;k++){
    const [j,sgn]=p[k],b=x>>k&1;
    if(b){g|=1<<j;if(sgn)rev^=1;}
    if(b!==Number(sgn))tr|=1<<j;
   }
   can=Math.min(can,tr);gcan=Math.min(gcan,g);if(g===x&&rev)even=false;
  }
  o[x]=can;
  if(even&&gcan===x)graphs[pop(x)]++;
 }
 ok(graphs.every((v,k)=>v===t[k]),'even graph grading');
 const C=[...new Set(o)], idx=new Map(C.map((c,i)=>[c,i])), Q=C.map(c=>{
  const R=Array(C.length).fill(0n);for(let j=0;j<N;j++)R[idx.get(o[c^(1<<j)])]++;return R;
 });
 const conv=C.map(c=>idx.get(o[(M-1)^c]));
 ok(conv.filter((j,i)=>i===j).length===Number(t.reduce((s,x,k)=>s+(k%2?-x:x),0n)),'converse trace');
 let B=C.map((_,i)=>C.map((_,j)=>BigInt(i===j)));
 for(let l=0;l<=5;l++){
  const lam=k=>BigInt(N-2*k)**BigInt(l);
  const tr=B.reduce((z,R,i)=>z+R[i],0n),tw=B.reduce((z,R,i)=>z+R[conv[i]],0n);
  ok(tr===t.reduce((z,v,k)=>z+lam(k)*v,0n),'flip trace');
  ok(tw===t.reduce((z,v,k)=>z+(k%2?-1n:1n)*lam(k)*v,0n),'twisted flip trace');
  B=B.map(R=>C.map((_,j)=>R.reduce((z,v,k)=>z+v*Q[k][j],0n)));
 }
}
const known=[1n,1n,1n,2n,4n,12n,56n,456n,6880n,191536n,9733056n];
for(let n=0;n<=10;n++){
 const t=spectrum(n);
 ok(t.reduce((s,x)=>s+x,0n)===known[n],'A000568 at '+n);
 if(n<=5)brute(n,t);
}
for(let k=2;k<=8;k++){
 const n=Math.floor(3*k/2);
 ok(spectrum(n)[k]===spectrum(n+1)[k]&&spectrum(n)[k]>(spectrum(n-1)[k]??0n),'sharp stable threshold');
}
console.log('A000568 through n=10; independent graph, tournament and flip checks through n=5; sharp stability through k=8.');
for(let n=3;n<=6;n++) console.log(n,spectrum(n).map(String).join(','));
console.log('stable k=0..8: '+Array.from({length:9},(_,k)=>spectrum(Math.floor(3*k/2))[k]??0n).join(','));
