"use strict";
function count(p,b,d) {
 const L=b+1, C=Array.from({length:d},()=>Array(L).fill(0));
 let total=0;
 function test() {
  const w=Array.from({length:p+1},()=>Array(L).fill(0));
  w[p][0]=1;
  for(let i=p;i>=d;i--)for(let j=0;j<d;j++)for(let l=0;l<L;l++)if(w[i][l])for(let k=1;k+l<L;k++)
   w[i-d+j][l+k]=(w[i-d+j][l+k]+w[i][l]*C[j][k])%p;
  if(w.slice(0,d).every(v=>v.every(c=>c===0)))total++;
 }
 function go(j){if(j===d*b){test();return;}for(let x=0;x<p;x++){C[Math.floor(j/b)][j%b+1]=x;go(j+1);}}
 go(0);return total;
}
const out=[];
const cases=[];
for(const p of [2,3,5,7])for(let d=1;d<=p;d++)for(let b=1;b<=Math.min(2,p-1);b++)if(p**(d*b)<=400000)cases.push([p,b,d]);
for(const [p,b] of [[5,3],[5,4],[7,3]])cases.push([p,b,2]);
for(const [p,b,d] of cases){
 const s=p-d,u=Math.min(d,s);
 const t=Math.max(0,d-s,Math.ceil((u+d-s)/2));
 const want=p**(d===2&&p%2?2*b+1-Math.ceil(2*(b+1)/(p-1)):b===1?u:d-t+u);
 const got=count(p,b,d);if(got!==want)throw Error(JSON.stringify([p,b,d,got,want]));out.push([p,b,d,got]);
}
console.log(out);
