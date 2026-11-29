"use strict";
const assert=(p,m="assertion failed")=>{if(!p)throw Error(m)};
const residue=(a,p)=>(a%p+p)%p;
function verifyCubic(q){
  const shifts=[0,1,2,3], sq=new Int32Array(q).fill(-1), labels=new Set();
  for(let x=0;x<q;x++) sq[x*x%q]=x;
  // x+y+z=0 and x^2+y^2+z^2=6 give y^2+xy+x^2=3.
  for(let x=0;x<q;x++){
    const w=sq[residue(12-3*x*x,q)];
    if(w<0)continue;
    for(const v of [w,-w]){
      const y=residue((v-x)*((q+1)/2),q),z=residue(-x-y,q);
      assert(residue(x*x+y*y+z*z,q)===6);
      const t=(x*x%q*x+y*y%q*y+z*z%q*z)%q;
      for(const d of shifts)labels.add((t+d)%q);
    }
  }
  let allNonSquares=0,free=0;
  for(let t=0;t<q;t++){
    if(!labels.has(t))free++;
    if(shifts.every(d=>sq[residue(108-3*(t-d)**2,q)]<0)){
      allNonSquares++; assert(!labels.has(t));
    }
  }
  return {q,allNonSquares,actualHoles:free};
}
function verifyParabola(q,k){
  let obligations=[];
  for(let x=1;x<q;x++)for(let y=x;y<q;y++)if(x*y%q===k)
    obligations.push((1<<x)|(1<<y)|(1<<((x+y)%q)));
  const edges=Array.from({length:obligations.length},()=>0);
  const degrees=Array(q).fill(0);
  obligations.forEach((a,i)=>{
    for(let x=0;x<q;x++)if(a>>x&1)degrees[x]++;
    obligations.forEach((b,j)=>{if(i!==j && (a&b))edges[i]|=1<<j;});
  });
  assert(Math.max(...degrees)<=2);
  function match(v){
    if(!v)return 0;
    const bit=v&-v, i=31-Math.clz32(bit);
    const next=v^bit;
    let best=match(next);
    for(let ns=next&edges[i];ns;ns&=ns-1)
      best=Math.max(best,1+match(next^(ns&-ns)));
    return best;
  }
  const viaDual=obligations.length-match((1<<obligations.length)-1);
  let optimal=q;
  for(let a=0;a<(1<<q);a++){
    if(!obligations.every(h=>h&a))continue;
    let c=0;for(let b=a;b;b&=b-1)c++;
    optimal=Math.min(optimal,c);
  }
  assert(optimal===viaDual);
  return {q,k,obligations:obligations.length,minimumDeletes:optimal};
}
for(const q of [101,1009,10007,65537])console.log(verifyCubic(q));
for(const q of [5,7,11,13,17])for(const k of [1,2,3])console.log(verifyParabola(q,k));
