"use strict";
const assert = require("node:assert/strict");
const run = (x, word) => word.reduce((h,c)=>Math.abs(h-c),x);
function normalize(xs) {
  const out=[];
  for (const [l,u] of xs.filter(([l,u])=>l<=u).sort(([a],[b])=>a-b)) {
    if (out.length && l<=out.at(-1)[1]+1) out.at(-1)[1]=Math.max(out.at(-1)[1],u);
    else out.push([l,u]);
  }
  return out;
}
function inverse(word,b) {
  const blocks=[];
  let r=0;
  for (const c of word) {
    if(c<2) r+=c;
    else {
      blocks.push([false,r,b]); b=(b+r)%2; r=0;
      blocks.push([true,c,b]); b=(b+c)%2;
    }
  }
  blocks.push([false,r,b]);
  let ranges=[[0,0]];
  for (const [hot,c,p] of blocks.reverse()) {
    if (!hot) {
      const w=Math.ceil((c-p)/2);
      ranges=ranges.map(([l,u])=>[l===0?0:l+w,u+w]);
    } else {
      const q=(p+c)%2;
      const line=(lo,hi)=>[Math.max(0,Math.ceil((lo+c-p)/2)),Math.floor((hi+c-p)/2)];
      ranges=normalize(ranges.flatMap(([l,u])=>[line(2*l+q,2*u+q),line(-2*u-q,-2*l-q)]));
    }
  }
  return ranges;
}
let checks=0;
for(let l=0;l<=6;l++) for(let i=0;i<5**l;i++) {
  const d=[]; let n=i;
  for(let k=0;k<l;k++){d.push(n%5);n=Math.floor(n/5);}
  const R=[inverse(d,0),inverse(d,1)];
  for(let x=0;x<=12;x++) {
    const b=x%2,z=(x-b)/2;
    assert.equal(R[b].some(([l,u])=>l<=z&&z<=u),run(x,d)<=1);
    checks++;
  }
}
for(let h=1;h<=14;h++) {
  const d=Array.from({length:h},(_,i)=>2*3**(h-1-i));
  const r=inverse(d,0);
  assert.equal(r.length,2**(h-1));
  assert.ok(r.every(([a,b])=>a===b&&run(2*a,d)===0));
}
const P=[3,5,7,11,17,29,41,43,47,53];
function driver(p){
  let a=[];
  for(let j=1;j<p.length-1;j++){
    const b=[(p[j]-p[j-1])/2];
    for(const c of a)b.push(Math.abs(b.at(-1)-c));
    a=b;
  }
  return a;
}
for(const q of [0,13,19,23,31,37]){
  const p=q?[...P,q].sort((a,b)=>a-b):P;
  const d=driver(p);
  assert.equal(run(3,d),q?1:2);
  console.log(q,d.join(","),JSON.stringify(inverse(d.slice(1),1)));
}
console.log(checks);
