// Exact finite search; node file.js
const leastWitness = (W,capmax)=>{function gcd(a,b){return b?gcd(b,a%b):a}const vs=Array.from({length:W},(_,i)=>i).filter(i=>gcd(i,W)===1),inV=new Set(vs);
const P=[3,5,7,11,13,17,19,23].filter(p=>W%p===0);function solve(a,b){if(W%3===0&&(a%3||b%3))return null;if(P.some(p=>((a%p===0)!==(b%p===0))||(a%p!==0&&a%p===b%p)))return null;const g=Array.from({length:W},(_,x)=>inV.has(x)?[a,b].map(d=>[(x+d)%W,d]).filter(([y])=>inV.has(y)):[]),r=Array.from({length:W},()=>[]);for(const x of vs)for(const [y] of g[x])r[y].push(x);
let seen=new Set(),s=[];function dfs(x){if(seen.has(x))return;seen.add(x);for(const [y] of g[x])dfs(y);s.push(x);}for(const x of vs)dfs(x);seen=new Set();function back(x,c){if(seen.has(x))return;seen.add(x);c.push(x);for(const y of r[x])back(y,c);}
for(const x of s.reverse()){if(seen.has(x))continue;const c=[];back(x,c);const C=new Set(c),edge=x=>g[x].filter(([y])=>C.has(y)),v=c.find(x=>edge(x).length===2);
if(v!==undefined){const words=[];for(const [z,d] of edge(v)){const tmp=[[z,[d]]],touch=new Set([z]);for(let i=0;i<tmp.length;i++){const [x,w]=tmp[i];if(x===v){words.push(w);break}for(const [y,d] of edge(x))if(!touch.has(y)){touch.add(y);tmp.push([y,[...w,d]])}}}return {v,words};}if(edge(x).length){const w=[];let y=x;do{const [z,d]=edge(y)[0];w.push(d);y=z;}while(y!==x);const k=w.findIndex((_,i)=>{const n=i+1;return w.length%n===0&&w.every((x,j)=>x===w[j%n]);})+1;if(k&(k-1))return {v:x,w};}
}return null;}for(let b=3;b<=capmax;b++){const out=[];for(let a=1;a<=b-2;a++){const s=solve(a,b);if(s)out.push({a,b,...s});}if(out.length)return out;}return []};

const cases = [[3,6,[[3,6]]],[15,6,[[3,6]]],[105,9,[[3,9],[6,9]]],[1155,45,[[15,45],[30,45]]],[15015,60,[[45,60]]],[255255,90,[[75,90]]]];
for(const [W,B,expect] of cases){
 const got=leastWitness(W,B);
 if(JSON.stringify(got.map(({a,b})=>[a,b]))!==JSON.stringify(expect))throw Error('wrong frontier at '+W);
 for(const {v,w,words} of got){
  const obs=u=>{const n=u.length,q=n&-n;return !u.every((d,i)=>d===u[(i+q)%n]);};
  let cycle=w??words.find(obs);
  if(!cycle){const [u,v]=words;if(u.length===v.length)cycle=[...u,...u,...v];else cycle=[...Array(2*v.length).fill(u).flat(),...Array(u.length).fill(v).flat()];}
  let g=(a,b)=>b?g(b,a%b):a,x=v;
  for(const d of cycle){x=(x+d)%W;if(g(x,W)!==1)throw Error('nonunit');}
  if(x!==v)throw Error('not closed');
  const n=cycle.length, q=n&-n;
  if(cycle.every((d,i)=>d===cycle[(i+q)%n]))throw Error('dies under Pascal');
 }
 console.log(W,B,JSON.stringify(expect));
}
