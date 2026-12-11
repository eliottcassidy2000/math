import assert from 'node:assert/strict';
const yes=w=>!['AD','DA','BC','CB'].includes(w.replace(/[E-Z]/g,'').slice(0,2));
function neighbors(w){
 const a=[];
 for(let i=0;i+1<w.length;i++){const u=w.slice(0,i)+w[i+1]+w[i]+w.slice(i+2); if(yes(u))a.push([u,i+1]);}
 return a;
}
function bfs(w){
 const q=[w],d=new Map([[w,0]]);
 for(let i=0;i<q.length;i++)for(const [u] of neighbors(q[i]))if(!d.has(u)){d.set(u,1+d.get(q[i]));q.push(u);}
 return d;
}
function perms(w){return w?[...w].flatMap((c,i)=>perms(w.slice(0,i)+w.slice(i+1)).map(v=>c+v)):[''];}
function gapCost(p,a,b){
 let z=Array.from({length:5},(_,i)=>i===a?0:Infinity);
 for(const h of p)z=z.map((_,i)=>i===h?Infinity:Math.min(...z.map((c,j)=>c+Math.abs(i-j))));
 return Math.min(...z.map((c,i)=>c+Math.abs(b-i)));
}
const tables=new Map();
function get(s,t){
 const key=s+t;if(tables.has(key))return tables.get(key);
 const ans=[],visited=new Set([s]);
 function walk(w,p){
  if(w===t){ans.push([p.length,Array.from({length:25},(_,i)=>gapCost(p,(i/5)|0,i%5))]);return;}
  for(const [u,g] of neighbors(w))if(!visited.has(u)){visited.add(u);walk(u,[...p,g]);visited.delete(u);}
 }
 walk(s,[]);tables.set(key,ans);return ans;
}
function gap(w,s){return w.slice(0,w.indexOf(s)).replace(/[E-Z]/g,'').length;}
function formula(x,y){
 const A=x.replace(/[E-Z]/g,''),B=y.replace(/[E-Z]/g,''),S=x.replace(/[A-D]/g,'');
 let inv=0;for(let i=0;i<S.length;i++)for(let j=i+1;j<S.length;j++)inv+=+(y.indexOf(S[i])>y.indexOf(S[j]));
 const inds=[...S].map(c=>5*gap(x,c)+gap(y,c));
 return inv+Math.min(...get(A,B).map(([l,F])=>inds.reduce((s,i)=>s+F[i],l)));
}
let pairs=0;
for(const [w,k] of [['ABCD',1],['ABCDE',1],['ABCDEF',3],['ABCDEFG',41]]){
 const a=perms(w).filter(yes).filter((_,i)=>i%k===0);
 for(const x of a){const d=bfs(x);for(const y of a){assert.equal(formula(x,y),d.get(y));pairs++;}}
}
assert.equal(formula('AEBDFC','DFCAEB'),13);
console.log({pairs,cachedEndpointPairs:tables.size});