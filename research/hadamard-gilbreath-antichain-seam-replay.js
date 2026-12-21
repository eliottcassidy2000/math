'use strict';
// Exhaustive replay and uniform centrally symmetric menu subtheorem.
const assert = require('node:assert/strict');
const unique=x=>[...new Set(x)];
const min=a=>unique(a).filter(x=>!a.some(y=>x!==y&&(x&y)===y));
const subsets = n => Array.from({length:(1<<n)-1},(_,i)=>Array.from({length:n},(_,j)=>j+1).filter((_,j)=>((i+1)>>j)&1));
let tested=0,rectangles=0,strict=0;
function run(a,b,c) {
  const l=new Map(),r=new Map(),seen=new Set();
  b.forEach((v,i)=>{for(const x of a) for(const y of c){
    let u=Math.abs(x-v),w=Math.abs(y-v);
    l.set(u,(l.get(u)||0)|(1<<i));r.set(w,(r.get(w)||0)|(1<<i));
    seen.add([u,w].join(','));
  }});
  const A=[...l.values()],B=[...r.values()];
  const split=min(A).every(x=>min(B).every(y=>x&y));
  assert.equal(split,seen.size===A.length*B.length);
  return {A,B,split};
}
for(const a of subsets(4))for(const b of subsets(4))for(const c of subsets(4)){
  let {A,B,split}=run(a,b,c);
  if(A.length<2||B.length<2) continue;
  tested++;
  if(split) {
    rectangles++;
    const sig=(M,i)=>M.map(x=>(x>>i)&1).join('');
    if(!A.reduce((x,y)=>x&y)&&!B.reduce((x,y)=>x&y)&&
       [A,B].every(M=>new Set(b.map((_,i)=>sig(M,i))).size===b.length)) strict++;
  }
}
assert.deepEqual([tested,rectangles,strict],[2859,893,12]);

// A centrally symmetric uniform menu S splits iff it is a complete AP.
// Translate min to 0 and write max M. Compatibility with the maximal
// difference forces every attained difference d to lie in S or M-S=S.
// Closure under nonnegative differences implies S={0,g,2g,...,M},
// where g is its smallest positive element (the singleton is trivial).
// Conversely a complete AP allows min(S) as the shared middle for ALL
// output pairs. Thus genuinely hidden rank-one seams for uniform menus
// require asymmetry: {1,2,4} is the smallest example by menu size.
let symmetric=0;
for(const S of subsets(10)){
  if(!S.every(x=>S.includes(S[0]+S.at(-1)-x)))continue;
  const ap=S.every((x,i)=>i<2||x-S[i-1]===S[1]-S[0]);
  assert.equal(run(S,S,S).split,ap);symmetric++;
}
console.log({tested,rectangles,strict,symmetric});
