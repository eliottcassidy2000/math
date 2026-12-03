"use strict";
const A=require("node:assert/strict");
function h(a){const n=a.length,N=1<<n,all=N-1,T=new Uint32Array(N*n);
 for(let j=0;j<n;j++)T[(1<<j)*n+j]=1;
 for(let s=1;s<N;s++){let xs=s;while(xs){let x=xs&-xs;xs^=x;let j=31-Math.clz32(x),v=T[s*n+j],ys=a[j]&(all^s);if(v)while(ys){let y=ys&-ys;ys^=y;T[(s|y)*n+31-Math.clz32(y)]+=v;}}}
 return a.reduce((z,x,i)=>z+T[all*n+i],0);
}
function strong(a){let u=1,v=1;const A=(1<<a.length)-1;for(let t=0;t<a.length;t++)for(let i=0;i<a.length;i++){if(u>>i&1)u|=a[i];if(v>>i&1)v|=A^a[i]^(1<<i);}return u===A&&v===A;}

const W={
 "3": [
  2,
  4,
  1
 ],
 "5": [
  10,
  4,
  9,
  2
 ],
 "9": [
  4,
  25,
  2,
  21,
  5
 ],
 "11": [
  10,
  8,
  19,
  20,
  3
 ],
 "13": [
  12,
  17,
  2,
  22,
  5
 ],
 "15": [
  18,
  12,
  9,
  17,
  6
 ],
 "17": [
  26,
  16,
  27,
  18,
  32,
  15
 ],
 "19": [
  8,
  13,
  1,
  52,
  7,
  23
 ],
 "25": [
  26,
  32,
  51,
  22,
  34,
  9
 ],
 "41": [
  36,
  49,
  10,
  19,
  37,
  12
 ],
 "49": [
  10,
  16,
  19,
  6,
  41,
  79,
  31
 ],
 "61": [
  60,
  13,
  16,
  116,
  34,
  6,
  55
 ],
 "81": [
  110,
  120,
  66,
  20,
  101,
  12,
  40
 ],
 "85": [
  114,
  104,
  91,
  1,
  106,
  12,
  40
 ],
 "113": [
  34,
  16,
  67,
  23,
  101,
  14,
  43
 ],
 "121": [
  82,
  4,
  105,
  51,
  70,
  19,
  42
 ],
 "145": [
  120,
  101,
  65,
  22,
  70,
  28,
  40
 ],
 "169": [
  62,
  244,
  8,
  114,
  68,
  20,
  37,
  125
 ],
 "181": [
  218,
  108,
  217,
  128,
  10,
  157,
  184,
  18
 ],
 "221": [
  204,
  181,
  240,
  246,
  65,
  17,
  162,
  48
 ],
 "225": [
  220,
  9,
  58,
  64,
  42,
  11,
  54,
  126
 ],
 "289": [
  188,
  221,
  96,
  148,
  228,
  74,
  137,
  36
 ],
 "361": [
  86,
  80,
  138,
  211,
  36,
  207,
  148,
  19
 ],
 "441": [
  122,
  100,
  17,
  134,
  170,
  12,
  188,
  39
 ]
};

for(const [s,a] of Object.entries(W)){
 A.equal(h(a),Number(s));A.ok(strong(a));
 for(let i=0;i<a.length;i++)for(let j=0;j<a.length;j++)
  A.equal((a[i]>>j&1)+(a[j]>>i&1),i===j?0:1);
}
const table=[];
for(let t=3;t<=21;t+=2){
 const e=(t*t-1)/2,c=e+1,d=(t*t+3)/4;
 A.equal(t*t+e*e,c*c);A.equal(e+c,t*t);
 A.equal((d*(d-2))%t===0,15%t===0);
 A.ok(W[c]&&W[t*t]);
 table.push([t,e,c,d,t*t,15%t===0]);
}
A.deepEqual(table.filter(row=>row[5]).map(row=>row[3]),[3,7,57]);

function bmat(d){
 const n=d*d+1,B=Array.from({length:n},()=>Array(n).fill(0)),edge=(a,b)=>B[a][b]=B[b][a]=1;
 if(d===3){let base=[];for(let a=0;a<5;a++)for(let b=a+1;b<5;b++)base.push((1<<a)|(1<<b));
 for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)if(!(base[i]&base[j]))edge(i,j);
 }else{for(let i=0;i<5;i++)for(let j=0;j<5;j++){
  edge(5*i+j,5*i+(j+1)%5);edge(25+5*i+j,25+5*i+(j+2)%5);
  for(let k=0;k<5;k++)edge(5*i+j,25+5*k+(j+i*k)%5);
 }}
 return B;
}
function check(d,k,numer,den){
 let B=bmat(d),n=B.length,s=3250/n;
 let Q=B.map((x,i)=>x.map((b,j)=>numer+den*(k*b+(i===j?(k-1)/2:0))));
 for(let i=0;i<n;i++){
  A.equal(Q[i].reduce((a,b)=>a+b,0),57*den);
  for(let j=0;j<n;j++){
   A.equal(Q[i].reduce((z,v,x)=>z+v*Q[x][j],0)+den*Q[i][j],den*den*(s+(i===j?56:0)));
  }
 }
}
check(3,5,4,1);check(3,-5,15,2);check(7,3,7,10);check(7,-3,8,5);
A.equal(50*(35*9+15*49)/100,525);
A.equal(525+2*10*(15-10),625);
A.equal((1200-57*7+40*28+45*29-24*49),2050);
console.log({triangleRows:table,strongWitnesses:Object.keys(W).length,roundingBounds:[525,625]});