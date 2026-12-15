
function factor(n){const R=[];for(let p=2;p*p<=n;p+=p===2?1:2)if(n%p===0){R.push(p);while(n%p===0)n/=p;}if(n>1)R.push(n);return R;}
function optimize(B){
 const F=new Set;for(let u=0;5*u*u<=B;u++)for(let v=0;5*u*u+13*v*v<=B;v++){const n=5*u*u+13*v*v;if(n)F.add(n);}
 const mandatory=[...F].filter(n=>{const q=factor(n);return q.length===1&&q[0]===n;}).sort((a,b)=>a-b);
 const M=new Set(mandatory);const rem=[];
 for(const n of F){const q=factor(n);if(!q.some(p=>M.has(p)))rem.push(q);}
 const keys=[...new Set(rem.map(q=>q.join(',')))].map(s=>s.split(',').map(Number));const R=keys.filter(q=>!keys.some(p=>p.length<q.length&&p.every(a=>q.includes(a))));
 const memo=new Map;
 function min(E){if(!E.length)return [];const k=E.map(x=>x.join(',')).join(';');if(memo.has(k))return memo.get(k);
 E=E.sort((a,b)=>a.length-b.length);let best=null;
 for(const x of E[0]){const s=[x,...min(E.filter(z=>!z.includes(x)))];if(!best||s.length<best.length)best=s;}
 memo.set(k,best);return best;}
 const extra=min(R).sort((a,b)=>a-b);
 return {B,mandatory:mandatory.length,extra,remainingMinimal:R.length,total:mandatory.length+extra.length};
}

const assert=require("node:assert/strict");const out=[100,500,2000,10000,40000].map(optimize);assert.deepEqual(out.map(a=>a.total),[5,11,27,86,283]);console.log(out);
