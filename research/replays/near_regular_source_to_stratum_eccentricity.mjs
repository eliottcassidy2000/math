function run(n){
const es=[];for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)es.push([i,j]);
const total=1<<es.length, M=n/2, high=new Int16Array(total).fill(-1);
const boards=[];
const groups=Array.from({length:1<<n},()=>[]);
for(let s=0;s<total;s++){
 const out=Array(n).fill(0);
 for(let e=0;e<es.length;e++)out[es[e][(s>>e)&1]]++;
 if(out.some(d=>d!==M&&d!==M-1))continue;
 const c=out.reduce((v,d,i)=>v|((d===M)<<i),0);
 high[s]=c;boards.push(s);groups[c].push(s);
}
const adj=new Map(boards.map(s=>[s,es.map((_,e)=>s^(1<<e)).filter(x=>high[x]>=0)]));
let strata=0;let pairs=0,maxDist=0;const extras={}, frozen={};let maxWitness;const frozenWitness={};
for(const a of boards){
 const ds=new Int16Array(total).fill(-1); ds[a]=0;const q=[a];
 for(let at=0;at<q.length;at++)for(const v of adj.get(q[at])){
  if(ds[v]!==-1)continue;
  ds[v]=ds[q[at]]+1;q.push(v);
 }
 if(q.length!==boards.length)throw Error('disconnected');
 for(let C=0;C<groups.length;C++)if(groups[C].length){
  const V=Array.from({length:n},(_,i)=>i);
  const H=V.filter(i=>(C&high[a]&(1<<i))!==0), L=V.filter(i=>((C|high[a])&(1<<i))===0);
  const E=H.map(u=>L.flatMap((v,i)=>{const e=es.findIndex(([x,y])=>x===Math.min(u,v)&&y===Math.max(u,v));return es[e][(a>>e)&1]===u?[i]:[]}));
  function mx(i,used){if(i===E.length)return 0;let z=mx(i+1,used);for(const v of E[i])if(!((used>>v)&1))z=Math.max(z,1+mx(i+1,used|(1<<v)));return z}
  const want=es.length-2*H.length+mx(0,0), actual=groups[C].reduce((b,u)=>Math.max(b,ds[u]),-1);
  if(want!==actual)throw Error(JSON.stringify({a,C,want,actual}));strata++;
 }
 const col=i=>(high[a]>>i)&1;
 for(const b of boards)if(b>=a){
  const X=a^b;const par=Array.from({length:n},(_,i)=>i);const rt=u=>par[u]===u?u:rt(par[u]);const uses=new Set();
  let D=0;
  for(let e=0;e<es.length;e++)if((X>>e)&1){
   const [u,v]=es[e];par[rt(u)]=rt(v);uses.add(u);uses.add(v);D++;
  }
  const comps=new Map();
  for(const v of uses){const p=rt(v);if(!comps.has(p))comps.set(p,[]);comps.get(p).push(v)}
  const Fs=[...comps.values()].filter(C=>C.every(x=>col(x)===col(C[0]))),L=Fs.filter(C=>col(C[0])),R=Fs.filter(C=>!col(C[0]));
  const arc=(u,v)=>{const e=es.findIndex(([x,y])=>Math.min(u,v)===x&&Math.max(u,v)===y);return es[e][(a>>e)&1]===u};
  const N=L.map(C=>R.flatMap((B,i)=>C.some(u=>B.some(v=>arc(u,v)))?[i]:[]));
  function match(i,used){
   if(i===N.length)return 0;
   let w=match(i+1,used);
   for(const k of N[i])if(!((used>>k)&1))w=Math.max(w,1+match(i+1,used|(1<<k)));
   return w;
  }
  const want=D+2*(Fs.length-match(0,0));
  if(ds[b]!==want)throw Error(JSON.stringify({a,b,got:ds[b],want,Fs}));
  if(Fs.length && !frozenWitness[Fs.length])frozenWitness[Fs.length]={a,b,D,F:Fs.length,nu:match(0,0),distance:want,components:Fs};
  pairs++;extras[want-D]=(extras[want-D]??0)+1;frozen[Fs.length]=(frozen[Fs.length]??0)+1;
  if(want>maxDist){maxDist=want;maxWitness={a,b,D,F:Fs.length,nu:match(0,0)}}
 }
}
return {n,boards:boards.length,strata,pairs,extras,frozen,maxDist,maxWitness,frozenWitness};
}
console.log(JSON.stringify([run(2),run(4),run(6)],null,2));
