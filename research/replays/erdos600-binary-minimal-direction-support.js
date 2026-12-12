// Exact finite certificate; run with node. No dependencies.
const V=Array.from({length:81},(_,i)=>[1,3,9,27].map(q=>Math.floor(i/q)%3));
const mod=x=>(x%3+3)%3, enc=x=>x.reduce((s,z,i)=>s+mod(z)*3**i,0);
const neg=x=>enc(V[x].map(z=>-z)), plus=(x,y)=>enc(V[x].map((z,i)=>z+V[y][i]));
const dot=(x,y)=>mod(V[x].reduce((s,z,i)=>s+z*V[y][i],0));
const Q=([a,b,c,d])=>mod(a*b+c*c+d*d), all=V.map((_,i)=>i);
const S=all.filter(x=>x&&Q(V[x])===0);
const U=S.filter(x=>x<neg(x)), W=all.filter(x=>x&&x<neg(x)&&Q(V[x])!==0);
const mu=(a,b)=>(a&1?b:0)^(a&2?[0,2,3,1][b]:0);
const by=new Map(), chart=new Map(), typ={};
for(const b of all.filter(x=>x&&x<neg(x))){
 const ix=U.filter(u=>dot(u,b)).slice(1), d=ix.length;
 chart.set(b,ix);
 const rows=W.map(w=>{
  const row=ix.map(()=>0);
  function add(s,c){const i=ix.indexOf(Math.min(s,neg(s)));if(i>=0)row[i]^=mu(c,s>neg(s)?1+dot(s,b):1);}
  for(const s of S){const t=plus(w,neg(s));if(S.includes(t)){add(s,1);add(t,1+dot(s,b));}}
  return row.map(c=>[0,1,2,3].map(z=>mu(c,z)));
 });
 const v=new Uint8Array(d), hist={};
 let minimum=31;
 for(let k=1;k<4**d;k++){
  for(let i=0,z=k;i<d;i++,z>>=2)v[i]=z&3;
  if(v.find(c=>c)!==1)continue; // one representative per F4 projective word
  const support=[];
  rows.forEach((row,j)=>{let c=0;for(let i=0;i<d;i++)c^=row[i][v[i]];if(c)support.push(W[j]);});
  const w=support.length;hist[w]=(hist[w]||0)+1;minimum=Math.min(minimum,w);
  if(w===8){const key=support.join(","), bank=by.get(key)??[];bank.push({b,k});by.set(key,bank);}
 }
 if(minimum!==8)throw Error("distance");
 const shape=d+":"+Object.entries(hist).map(x=>x.join("=")).join(",");
 typ[shape]=(typ[shape]||0)+1;
}
const sizes={};
for(const bank of by.values()){
 let sp=new Set([0]);for(const {b} of bank)sp=new Set([...sp,...[...sp].map(x=>plus(x,b)),...[...sp].map(x=>plus(x,neg(b)))]);
 if(sp.size!==3**bank.length)throw Error("dependent frequencies");
 sizes[bank.length]=(sizes[bank.length]||0)+1;
}
if(sizes[1]!==300||sizes[3]!==30||by.size!==330)throw Error("minimum support census");
const moves=all.map(x=>all.map(y=>plus(x,y)));
const G=all.map(x=>all.map(y=>x!==y&&S.includes(moves[x][neg(y)])));
const pairs=W.flatMap(w=>all.map(x=>[x,moves[x][w]]));
const conflicts=pairs.map(([a,b])=>pairs.map(([c,d],j)=>a===c||a===d||b===c||b===d||
  G[a][c]+G[a][d]+G[b][c]+G[b][d]>=3?j:-1).filter(j=>j>=0));
if(conflicts.some(s=>s.length!==290))throw Error("pair conflicts");
const routes=W.map(w=>S.map(s=>[s,moves[w][neg(s)]]).filter(([s,t])=>S.includes(t)));
if(routes.some(r=>r.length!==6))throw Error("routes");
const cache=new Map();
function edgeBank(b,k){
 const key=b+":"+k;if(cache.has(key))return cache.get(key);
 const ix=chart.get(b), a=new Uint8Array(81*81);
 for(const u of U){const j=ix.indexOf(u),c=j<0?0:(k>>(2*j))&3;
  for(const x of all){const bit=mu(c,1+dot(b,x))>>1;a[x*81+u]=bit;a[moves[x][u]*81+neg(u)]=bit;}
 }
 cache.set(key,a);return a;
}
const ids=pairs.map((_,i)=>i),orders=Array.from({length:24},(_,j)=>{
 if(j===0)return ids;
 const r=ids.slice();let s=Math.imul(j,0x9e3779b9)>>>0;
 for(let k=r.length-1;k>0;k--){s=(Math.imul(1664525,s)+1013904223)>>>0;const i=s%(k+1);[r[i],r[k]]=[r[k],r[i]];}
 return r;
});
let n=0,minEligible=2430,minPack=41,hist={},packs={};
for(const bank of by.values())for(let mask=1;mask<1<<bank.length;mask++){
 const v=new Uint8Array(81*81);for(let j=0;j<bank.length;j++)if(mask>>j&1){
  const a=edgeBank(bank[j].b,bank[j].k);for(let x=0;x<v.length;x++)v[x]^=a[x];
 }
 const elig=new Uint8Array(2430);let e=0,active=0;
 for(let i=0;i<W.length;i++){let q=false;for(const x of all){
  let c=0;for(const [s,t] of routes[i])c+=v[x*81+s]^v[moves[x][s]*81+t];
  q||=c%2===1;e+=+(c%3!==0);elig[i*81+x]=+(c%3!==0);
 }active+=q;}
 if(active!==8)throw Error("reconstruction");
 let best=0;for(const order of orders){const left=elig.slice();let q=0;
  for(const i of order)if(left[i]){q++;for(const j of conflicts[i])left[j]=0;}
  best=Math.max(best,q);
 }
 n++;minEligible=Math.min(e,minEligible);minPack=Math.min(best,minPack);
 hist[e]=(hist[e]||0)+1;packs[best]=(packs[best]||0)+1;
}
if(n!==510||minEligible!==1350||minPack!==27)throw Error("escape census");
console.log({typ,sizes,binaryClasses:300*3+30*63,representatives:n,minEligible,minPack,hist,packs});
