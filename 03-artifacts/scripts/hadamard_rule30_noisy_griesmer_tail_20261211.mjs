import assert from 'node:assert/strict';
const pc=x=>{let s=0;while(x){x&=x-1;s++;}return s;};
let best=19;
for(let a=1;a<256;a++){
 let v=0;for(let i=0;i<8;i++)if(a>>i&1)v^=2787<<i;
 best=Math.min(best,pc(v));
}
assert.equal(best,7);
let count=0,maxGap=0;
for(let d=1;d<=768;d++){
 const q=Math.ceil(d/128),delta=128*q-d;
 const layouts=[[[1,7],[2,6],[3,5],[4]],[[1,7],[2,6],[3,5]],[[1,7],[2,6],[3,4]],[[1,7],[3,5],[2,4]],[[2,6],[3,5],[1,4]]];
 const active=k=>(delta>>(k-1))&1;
 const options=layouts.filter(L=>Array.from({length:7},(_,j)=>j+1).every(k=>!active(k)||L.some(B=>B.includes(k)))).map(L=>L.map(B=>B.filter(active)).filter(B=>B.length)).sort((a,b)=>a.length-b.length);
 const bins=options[0];
 if(bins.length>q){maxGap=d;continue;}
 const v=Array(256).fill(q);
 for(const B of bins){let shift=0;for(const k of B){
  for(let j=1;j<1<<k;j++)v[j<<shift]--;
  shift+=k;
 }}
 const g=v.slice(1).reduce((a,b)=>a+b,0);
 assert.equal(g,Array.from({length:8},(_,i)=>Math.ceil(d/(1<<i))).reduce((a,b)=>a+b,0));
 let min=Infinity;
 for(let a=1;a<256;a++){let w=0;for(let m=1;m<256;m++)if(pc(a&m)%2)w+=v[m]; min=Math.min(min,w);}
 assert.equal(min,d);count++;
}
assert.equal(maxGap,264);
console.log({golaySubcodeDistance:best,checked:count,highestNotCoveredByPairedBins:maxGap});