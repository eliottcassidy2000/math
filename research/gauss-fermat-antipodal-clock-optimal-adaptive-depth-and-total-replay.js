'use strict';
const assert=require('node:assert/strict');
const run=(f)=>{const A=[0,1,2,3].map(t=>Array.from({length:8},(_,i)=>t===3?i>>1:(i>>1)===t?i&~1:i));const replies=A.map(a=>[...new Set(a)]);const memo=new Map();function win(D,S,l){if(l.filter(x=>x>=0).length<=1)return true;if(D+S===0)return false;const k=[D,S,l.join(",")].join("/");if(memo.has(k))return memo.get(k);let ok=false;for(let t=0;t<4;t++){if((t===3?S:D)===0)continue;if(replies[t].every(r=>win(D-(t!==3),S-(t===3),l.map((v,i)=>v<0?-1:v-(A[t][i]!==r))))){ok=true;break;}}memo.set(k,ok);return ok;}return Array.from({length:10},(_,d)=>[d,Array.from({length:13},(_,s)=>s).find(s=>win(d,s,Array(8).fill(f)))??null]);};
for(let f=0;f<=3;f++){
 const rows=new Map(run(f));
 for(let d=0;d<2*f+1;d++)assert.equal(rows.get(d),null);
 assert.equal(rows.get(2*f+1),1);assert.equal(rows.get(2*f+2),0);
}
console.log('Four lie budgets: exact adaptive Pareto endpoints pass');