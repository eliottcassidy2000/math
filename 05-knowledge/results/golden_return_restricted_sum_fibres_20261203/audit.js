"use strict";

const mod=(x,p)=>(x%p+p)%p;
function polys(n){
 let V=[[1,0]];
 for(let i=1;i<=n;i++){let [a,b]=V.at(-1);V.push([b,a+b]);}
 const [a,b]=V[n],q00=a-1,q01=b,q11=a+b-1,P=Math.abs(q00*q11-q01*q01);
 const key=(a,b)=>mod(q11*a-q01*b,P)*P+mod(q00*b-q01*a,P);
 const M=1<<n,F=M-1,R=new Map(),C=new Map(),A=new Int32Array(M),B=new Int32Array(M),W=new Uint8Array(M);
 for(let s=0;s<M;s++){
  if(s){const l=s&-s,j=31-Math.clz32(l),t=s^l;A[s]=A[t]+V[j][0];B[s]=B[t]+V[j][1];W[s]=W[t]+1;}
  const k=key(A[s],B[s]),h=R.get(k)||new Uint16Array(n+1);h[W[s]]++;R.set(k,h);
  if(s&&((s&(s<<1))||((s&1)&&(s>>(n-1)&1))))continue;
  if(k===0&&s!==0)continue;
  if(C.has(k))throw Error('duplicate canonical');C.set(k,s);
 }
 if(R.size!==P||C.size!==P)throw Error('coverage');
 return {n,P,R,C,W};
}
const add=(p,q,k=0)=>{for(let i=0;i<q.length;i++)if(q[i])p[i+k]=(p[i+k]||0)+q[i];return p;};
function productTrace(n,c){
 const M=[[[[1],null,null],[null,null,[1]],[[0,1],[0,1],null]],[[[1],[1],null],[null,null,null],[null,[0,1],null]]];
 let P=[[[1],[],[]],[[],[1],[]],[[],[],[1]]];
 for(let j=n-1;j>=0;j--){
  const G=M[c>>j&1];
  let R=Array.from({length:3},()=>Array.from({length:3},()=>[]));
  for(let a=0;a<3;a++)for(let b=0;b<3;b++)for(let k=0;k<3;k++)if(G[k][b])add(R[a][b],P[a][k],G[k][b].length-1);
  P=R;
 }
 let h=[];for(let i=0;i<3;i++)add(h,P[i][i]);
 let d=0;for(let x=c;x;x&=x-1)d++;
 let H=add(Array(n+1).fill(0),h,d);if(!c)H[n]++;
 return H;
}
function audit(){
 let checked=0,polynomial=0,table=[];
 for(let n=3;n<=19;n++){
  const {P,R,C,W}=polys(n),total=Array(n+1).fill(0),reached=Array(n+1).fill(0),canon=Array(n+1).fill(0);let tripleDoubles=0;
  for(let [key,p] of R){
   const a=C.get(key),w=W[a];if(p.some((z,j)=>j<w&&z))throw Error('minimal weight');
   if(key){canon[w]++;for(let j=1;j<=n/2;j++)if(Boolean(p[j])!==(j>=w))throw Error('coverage weight');}
   if(n<=12){if(productTrace(n,a).join()!==Array.from(p).join())throw Error('transfer');polynomial++;}
   if(n>=7){if(p[3]>2||(!key&&p[3]))throw Error('triple fibre');if(p[3]===2)tripleDoubles++;}
   for(let j=0;j<=n;j++)if(p[j]){total[j]+=p[j];if(key)reached[j]++;}
  }
  const z=R.get(0);for(let j=0;j<=n;j++)if(z[j]!==+(j===0||j===n)+2*+(n%2===0&&j===n/2))throw Error('zero');
  if(n>=7&&tripleDoubles!==n*(n-5)/2)throw Error('collision form');
  checked+=2**n-1;table.push({n,quotient:P,canon:canon.filter(v=>v),pair:reached[2],triple:reached[3],tripleDoubles});
 }
 for(let j=1;j<=10;j++){const c=Array.from({length:j},(_,i)=>2**(3*i)).reduce((a,b)=>a+b);const H=productTrace(3*j,c);
  let b=1;for(let i=0;i<=j;i++){if(H[i+j]!==b)throw Error('rod product');b=b*(j-i)/(i+1);}
 }
 return {checked,polynomial,table};
}

console.log(JSON.stringify(audit(),null,2));
