// Exact twelve-direction frontier certificate; run with node. No dependencies.
const V=Array.from({length:81},(_,i)=>[1,3,9,27].map(q=>Math.floor(i/q)%3));
const mod=x=>(x%3+3)%3, enc=x=>x.reduce((s,z,i)=>s+mod(z)*3**i,0);
const neg=x=>enc(V[x].map(z=>-z)), plus=(x,y)=>enc(V[x].map((z,i)=>z+V[y][i]));
const dot=(x,y)=>mod(V[x].reduce((s,z,i)=>s+z*V[y][i],0));
const Q=([a,b,c,d])=>mod(a*b+c*c+d*d), all=V.map((_,i)=>i);
const S=all.filter(x=>x&&Q(V[x])===0);
const U=S.filter(x=>x<neg(x)), W=all.filter(x=>x&&x<neg(x)&&Q(V[x])!==0);
const mu=(a,b)=>(a&1?b:0)^(a&2?[0,2,3,1][b]:0);
const by=new Map(), chart=new Map(), typ={};
const bits=new Map(W.map((w,i)=>[w,1<<i])), low=[];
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
  if(w<=12)low.push({b,k,s:support.reduce((a,i)=>a|bits.get(i),0)});
  if(w===8){const key=support.join(","), bank=by.get(key)??[];bank.push({b,k});by.set(key,bank);}
 }
 if(minimum!==8)throw Error("distance");
 const shape=d+":"+Object.entries(hist).map(x=>x.join("=")).join(",");
 typ[shape]=(typ[shape]||0)+1;
}

const keys=new Map();
for(const u of low){const a=keys.get(u.s)??[];a.push(u);keys.set(u.s,a);}
const pop=x=>{x-=(x>>>1)&0x55555555;x=(x&0x33333333)+((x>>>2)&0x33333333);return Math.imul((x+(x>>>4))&0x0f0f0f0f,0x01010101)>>>24;};
const candidates=[...keys.keys()], set=new Set(candidates);
for(let i=0;i<candidates.length;i++)for(const b of keys.keys()){
 const s=candidates[i]|b;if(!set.has(s)&&pop(s)<=12){set.add(s);candidates.push(s);}
}
const moves=all.map(x=>new Uint8Array(all.map(y=>plus(x,y))));
const routes=W.map(w=>S.map(s=>[s,moves[w][neg(s)]]).filter(([s,t])=>S.includes(t)));
if(routes.some(r=>r.length!==6))throw Error("six routes");
const cache=new Map();
function bank(b,k,c){
 const tag=(b*65536+k)*4+c,v0=cache.get(tag);if(v0)return v0;
 const ix=chart.get(b),a=new Uint8Array(81*81);
 for(const u of U){const j=ix.indexOf(u),l=j<0?0:mu(c,(k>>(2*j))&3);
  for(const x of all){const z=mu(l,1+dot(b,x))>>1;a[x*81+u]=z;a[moves[x][u]*81+neg(u)]=z;}
 }
 const v=new Uint8Array(2430);
 for(let i=0;i<W.length;i++)for(const x of all){let z=0,j=0;for(const [s,t] of routes[i]){
   z|=(a[x*81+s]^a[moves[x][s]*81+t])<<j;j++;
 }v[i*81+x]=z;}
 cache.set(tag,v);return v;
}
// The same ten probes suffice for every translated normal form at weight 12.
const ids=Array.from({length:2430},(_,i)=>i);
for(let k=ids.length-1,z=427;k>0;k--){z=(Math.imul(z,1664525)+1013904223)>>>0;const j=z%(k+1);[ids[j],ids[k]]=[ids[k],ids[j]];}
const stats={};
for(const s of candidates){
 const w=pop(s);if(w<10)continue;
 const map=new Map;
 for(const u of low)if((u.s&s)===u.s){const a=map.get(u.b)??[];a.push(u);map.set(u.b,a);}
 const modes=[...map], tests=w===12?ids.slice(0,10):ids;
 const line=stats[w]??={supports:0,reps:0,classes:0,minEligible:w===12?null:2430,maxProbes:0};line.supports++;
 const seen=[];
 function walk(j,used,span){
  if(j===modes.length){
   if(used!==s)return;line.reps++;line.classes+=span.length;
   let e=0, probes=0;
   for(const i of tests){
    let mask=0;for(const q of seen)mask^=q[i];probes++;
    if(pop(mask)%3!==0){e++;if(w===12)break;}
   }
   if(!e)throw Error("unescaped normal form "+s);
   if(w<12)line.minEligible=Math.min(line.minEligible,e);
   line.maxProbes=Math.max(line.maxProbes,probes);return;
  }
  const [b,words]=modes[j],dependent=span.includes(b);
  walk(j+1,used,span);
  const next=dependent?span:[...span,...span.map(x=>moves[x][b]),...span.map(x=>moves[x][neg(b)])];
  for(const {k,s:mask} of words)for(let c=1;c<=(dependent?3:1);c++){
   seen.push(bank(b,k,c));walk(j+1,used|mask,next);seen.pop();
  }
 }
 walk(0,0,[0]);
}
const expected=[[10,300,480,2520,1242],[11,360,360,3240,1845],[12,9020,197000,13093440,null]];
for(const [w,s,r,c,e] of expected){
 const t=stats[w];if(t.supports!==s||t.reps!==r||t.classes!==c||t.minEligible!==e)throw Error("frontier census");
}
console.log({stats,tenProbes:ids.slice(0,10).map(i=>[W[Math.floor(i/81)],i%81])});
