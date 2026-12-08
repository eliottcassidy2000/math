'use strict';
const ck=(x,m)=>{if(!x)throw Error(m)};
const rng=n=>Array.from({length:n},(_,i)=>i);
const C=(n,r)=>{if(n<r||r<0)return 0;let x=1;for(let i=1;i<=r;i++)x=x*(n-i+1)/i;return x;};
function cell(k,j){return 1+j+k*C(j+1,2)}
function diag(a,b,t){return rng(Math.floor(t/a)+1).reduce((x,k)=>{
 const h=t-a*k;return x+(h%b?0:cell(k,h/b));
},0);}
for(let m=1;m<=48;m++){
 const r=m-1, k=Math.ceil(m/2);
 ck(diag(1,1,r)===rng(4).reduce((s,j)=>s+C(m,j+1),0),'four element truncation');
 const A=m%2?k*(k+1)*(k*k-3*k+8)/12:k*(k+1)*(k*k-k+6)/12;
 const B=m%2?k*k*(k*k-3*k+8)/6:k*(k+1)*(k*k-2*k+7)/6;
 ck(diag(1,2,r)===A&&diag(2,1,r)===B,'two parity quasipolynomials');
 for(let a=1;a<=5;a++)for(let b=1;b<=5;b++){
  let result=0;
  for(let i=0;i<=r;i++)for(let j=0;j<=r;j++)if(a*i+b*j===r)
   result+=C(j+1,1)+(i&&j?C(i,1)*C(j+1,2):0);
  ck(result===diag(a,b,r),'product coefficient');
 }
}
function test(g,weights,label,cuts,scale){
 const n=weights.length,k=cuts.length;
 const graph=rng(n+2*k).map(i=>rng(n+2*k).map(j=>+(i<j)));
 for(let h=0;h<k;h++)for(let s=0;s<2;s++)for(let i=0;i<n;i++){
  const a=n+2*h+s,on=+(cuts[h][label[i]]!==s);
  graph[a][i]=on;graph[i][a]=1-on;
 }
 let marked=0n,different=0n,W=rng(g).map(()=>0n);
 for(let i=0;i<n;i++){
  W[label[i]]+=weights[i];
  for(let j=i+1;j<n;j++){
   if(label[i]!==label[j])different+=weights[i]*weights[j];
   for(let a=n;a<n+2*k;a++) if(graph[a][i]&&graph[i][j]&&graph[j][a])marked+=weights[i]*weights[j];
  }
 }
 ck(marked===scale*different,'literal weighted cycles');
 const M=W.reduce((a,b)=>a+b,0n);
 ck((BigInt(g)-1n)*M*M-2n*BigInt(g)*different===BigInt(g)*W.reduce((a,b)=>a+b*b,0n)-M*M,'pair deficit');
}
for(const g of [2,3,4,6,8,12]){
 const lab=rng(29).map(i=>(i*i+3*i+1)%g),w=rng(29).map(i=>1n+BigInt((i*i+3*i)%19));
 test(g,w,lab,rng(g).map(i=>rng(g).map(j=>+(i===j))),2n);
 if((g&(g-1))===0){
  const par=x=>x?1^par(x&(x-1)):0;
  const walsh=rng(g-1).map(i=>rng(g).map(j=>par((i+1)&j)));
  test(g,w,lab,walsh,BigInt(g/2));
 }
}
console.log('1200 diagonal checks and exact tournament triangle sums for one-hot and Walsh cuts');
console.log('unshifted defects m=5..8:',rng(4).map(i=>2**(i+5)-1-diag(1,1,i+4)));
