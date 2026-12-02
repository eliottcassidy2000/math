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

const D=8,V=D+3,K=D+2;
const Q=Array.from({length:V+1},()=>Array(K+1).fill(0n));Q[0][0]=1n;
const C=[];
for(let n=1;n<=V;n++){
 const a=spectrum(n);
 for(let k=0;k<=K;k++){
  const c=(a[k]??0n)-Q[n][k];
  ok(c>=0n,'connected class count');
  if(c===0n)continue;
  C.push([n,k,c]);
  for(let i=V;i>=n;i--)for(let j=K;j>=k;j--){
   let f=1n;
   for(let r=1;i>=r*n&&j>=r*k;r++){
     f=f*(c+BigInt(r-1))/BigInt(r);
     Q[i][j]+=f*Q[i-r*n][j-r*k];
   }
  }
 }
}
const X=Array.from({length:D+1},()=>Array(3*D+1).fill(0n));X[0][0]=1n;
for(const [n,k,c] of C){
 const d=3*k-2*n;
 if(k<3||d<1||d>D)continue;
 for(let a=D;a>=d;a--)for(let b=3*D;b>=k;b--){
  let f=1n;for(let r=1;r*d<=a&&r*k<=b;r++){
   f=f*(c+BigInt(r-1))/BigInt(r);
   X[a][b]+=f*X[a-d*r][b-k*r];
  }
 }
}
const stable=X.map(P=>P.reduce((a,b)=>a+b,0n));
const cert=[1n,1n,4n,8n,26n,58n,168n,412n,1143n];
ok(stable.every((x,i)=>x===cert[i]),'stable defect counts');
console.log('stable counts: '+stable.join(', '));
for(let d=0;d<=D;d++){
 ok(X[d][3*d]===1n,'unique top-degree term');
 console.log(d+': '+X[d].flatMap((c,k)=>c?[c+'z^'+k]:[]).join(' + '));
}
const s=Array.from({length:14},(_,i)=>spectrum(i));
let tested=0;
for(let n=1;n<s.length;n++) for(let k=0;k<s[n].length;k++){
 const d=3*k-2*n;if(d<0||d>D)continue;
 let t=0n;for(let j=k;j>=0;j-=2)t+=X[d][j]??0n;
 ok(s[n][k]-(s[n-1][k]??0n)===t,'independent full spectrum front');
 tested++;
}
console.log('Independent spectrum verified '+tested+' exact support-front entries.');
