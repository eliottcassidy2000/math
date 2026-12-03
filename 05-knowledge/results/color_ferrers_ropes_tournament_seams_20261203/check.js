"use strict";
const assert=require("node:assert/strict");
const sub={C:"CA",A:"B",B:"CA"};
const F=[0,1];
while(F.at(-1)<100000){F.push(F.at(-1)+F.at(-2));}
let W="C";
while(W.length<100000) W=[...W].map(c=>sub[c]).join("");
const layers=["","","C","CA","CAB"];
for(let j=5;j<F.length;j++)layers[j]=layers[j-1]+layers[j-2];
assert.equal(W.slice(0,F.at(-1)),layers.at(-1));
const color=j=>j===2?"C":j%2?"A":"B";
let parts=[],merges=0;
for(let n=1;n<=100000;n++){
  let j=2;
  if(parts.at(-1)===2){parts.pop(); j=3; merges++;}
  while(parts.at(-1)===j+1){parts.pop();j+=2;merges++;}
  parts.push(j);
  let r=n,greedy=[];
  for(let j=F.length-1;j>=2;j--)if(F[j]<=r){greedy.push(j);r-=F[j];}
  assert.deepEqual(parts,greedy);
  assert.equal(color(parts.at(-1)),W[n-1]);
  assert.equal(merges,n-parts.length);
  if(n<=1000) assert.equal(parts.map(j=>layers[j]).join(""),W.slice(0,n));
}
const pairs=n=>{const a=[];for(let i=0;i<n;i++)for(let j=i+2;j<n;j++)a.push([i,j]);return a;};
function check(n, yes){
  const P=pairs(n);
  const idx=new Map(P.map(([i,j],k)=>[[i,j].join(),k]));
  const masks=[...Array(2**P.length).keys()];
  function symmetry(s,t){
    return P.flatMap(([i,j],k)=> i>=s&&j<t?[[k,idx.get([s+t-1-j,s+t-1-i].join())]]:[]);
  }
  function fixed(code,test){return test.every(([i,j])=>((code>>i^code>>j)&1)===0);}
  const l=symmetry(0,n-1), r=symmetry(1,n), all=symmetry(0,n);
  assert.equal(masks.filter(c=>fixed(c,l)&&fixed(c,r)).length,2**(n-2+Math.floor((n-2)/2)));
  assert.equal(masks.filter(c=>fixed(c,l)&&fixed(c,r)&&fixed(c,all)).length,2**(n-2));
  for(let k=1;k<n-2&&2*k<n;k++){
    const b=pairs(n-k);
    const seen=b.map(e=>idx.get(e.join()));
    const overlap=symmetry(k,n-k);
    const counts=new Map(), valid=new Set();
    for(const c of masks) {
      let key=seen.map(j=>c>>j&1).join("");
      if(fixed(c,all))counts.set(key,(counts.get(key)||0)+1);
      if(fixed(c,overlap))valid.add(key);
    }
    for(const key of valid)assert.equal(counts.get(key),2**(k*(k+1)/2));
    assert.equal(valid.size,counts.size);
  }
}
for(let n=4;n<=7;n++)check(n);
console.log("OK: 100000 carry and stripe positions, 1000 physical rows, all tilings through seven vertices for the seam laws");

let frontier=[];
for(let i=0;i<100000;i++){
  const c=W[i];
  if(c==="C")frontier.push(2);
  else {const last=frontier.pop();assert.equal(last,c==="A"?2:3);frontier.push(last+1);}
  while(frontier.at(-2)===frontier.at(-1)+1){
    const rank=frontier.pop();frontier.pop();frontier.push(rank+2);
  }
  assert.equal(frontier.reduce((a,j)=>a+F[j],0),i+1);
  if(i<1000) assert.equal(frontier.map(j=>layers[j]).join(""),W.slice(0,i+1));
}
const choose=(n,k)=>{let a=1n;for(let i=1;i<=k;i++)a=a*BigInt(n-i+1)/BigInt(i);return a;};
assert.equal(choose(10,4),210n);
assert.equal(choose(27,10),8436285n);
console.log("OK: literal color dispatch and the 21/55 reflection counts");
