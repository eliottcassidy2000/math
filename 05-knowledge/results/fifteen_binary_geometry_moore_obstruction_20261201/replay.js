"use strict";
const assert=require("node:assert/strict");
function pop(k){let z=0;while(k){k&=k-1;z++;}return z;}
const bit=(a,b)=>pop(a&b)&1;
const points=Array.from({length:15},(_,i)=>i+1), lines=[];
for(const a of points)for(const b of points)if(a<b&&b<(a^b))lines.push([a,b,a^b]);
assert.equal(lines.length,35);
const flagCounts={};
for(const q of points)for(const line of lines){
 const w=[0,...points.map(l=>(bit(q,l)?29:30)+2*Number(line.includes(l)))];
 const slack=points.reduce((n,l)=>n+w[l]-(bit(q,l)?29:30),0);assert.equal(slack,6);
 const m=Array.from({length:16},(_,a)=>w.reduce((s,t,l)=>s+(-1)**bit(a,l)*(56-2*t),0)/16);
 assert.equal(m[0],0);assert(m.slice(1).every(z=>z>0&&Number.isInteger(z)));
 assert(m[q]>=2);
 const mins=points.filter(l=>w[l]===29);
 assert(points.every(a=>mins.some(l=>bit(l,q)&&bit(l,a))));
 const tag=[29,30,31,32].map(k=>w.filter(l=>l===k).length).join(",");
 flagCounts[tag]=(flagCounts[tag]||0)+1;
}
assert.deepEqual(flagCounts,{"8,4,0,3":105,"6,6,2,1":420});
const duads=Array.from({length:64},(_,i)=>i).filter(x=>pop(x)===2);
const syn=[];
for(const a of duads)for(const b of duads)if(a<b&&!(a&b)){
 const c=63^(a|b);if(b<c)syn.push([a,b,c]);
}
assert.equal(duads.length,15);assert.equal(syn.length,15);
assert(duads.every(a=>syn.filter(r=>r.includes(a)).length===3));
const five=Array.from({length:32},(_,a)=>a).filter(x=>x&&pop(x)%2===0);
assert.deepEqual([five.filter(x=>pop(x)===4).length,five.filter(x=>pop(x)===2&&!(x&1)).length,five.filter(x=>pop(x)===2&&(x&1)).length],[5,6,4]);
const cy=[1,2,3,4,5,6,7,8,9,10,12], pr=[4,8,12,16];
assert.equal(cy.filter(x=>!(x&(x-1))).length+pr.filter(x=>!(x&(x-1))).length,7);
assert.deepEqual([cy.filter(x=>x%2).length,cy.filter(x=>x%2===0).length,pr.length],[5,6,4]);
const ogg=[2,3,5,7,11,13,17,19,23,29,31,41,47,59,71];
assert.deepEqual(ogg.filter(x=>[1,7].includes(x%8)),[7,17,23,31,41,47,71]);
assert.deepEqual([ogg.filter(x=>x%4===1).length,ogg.filter(x=>x===2||x%8===7).length,ogg.filter(x=>x%8===3).length],[5,6,4]);
console.log({PG32Lines:lines.length,flagCounts,isotropicLines:syn.length,OggSplit:[7,8],MazurSplit:[7,8]});

{

const pop=x=>{let k=0;while(x){x&=x-1;k++;}return k},bit=(a,b)=>pop(a&b)&1;
const res=[];
for(let q=0;q<2;q++) {
 const base=Array.from({length:8},(_,i)=>!i?0:bit(i,q)?29:30), w=base.slice();
 const T=base.reduce((a,b)=>a+b);
 let total=0, pass=0,nozero=0,nozeroPass=0,example=null,bad=null;
 function score() {
  const cnt=Array.from({length:8},(_,a)=>w.reduce((s,v,l)=>s+(-1)**bit(a,l)*(56-2*v),0)/8);
  if(cnt.some(z=>z<0||!Number.isInteger(z)))return;
  total++;
  if(!cnt[0])nozero++;
  const mins=w.flatMap((z,i)=>z===29?[i]:[]);
  for(let a=0;a<8;a++)if(cnt[a]){
   const options=cnt.flatMap((v,b)=>v&&!mins.some(l=>bit(a,l)&&bit(b,l))?[b+8]:[]);
   let S=new Set([0]);for(const x of options)S=new Set([...S,...Array.from(S,k=>k^x)]);
   if(!S.has(8)){bad??={w:w.slice(),cnt,probe:a};return;}
  }
  pass++; if(!cnt[0])nozeroPass++;
  example??={w:w.slice(),cnt};
 }
 function rec(i,l){if(i===8){score();return;}for(let x=0;x<=l;x++){w[i]=base[i]+2*x;rec(i+1,l-x);}}
 rec(1,Math.floor((224-T)/2));
 res.push({q,total,pass,nozero,nozeroPass,example,bad});
}
assert.deepEqual(res.map(x=>[x.total,x.pass]),[[2269,2269],[7274,4579]]);
console.log({rankThreeFilters:res.map(x=>[x.total,x.pass])});

}
