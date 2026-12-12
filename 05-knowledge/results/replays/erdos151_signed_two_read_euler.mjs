function solve(C, initial) {
  const a=initial.slice(); let changed=true;
  while(changed) {
    changed=false;
    for(const c of C) {
      const q=c.filter(([v])=>a[v]===-1);
      const f=c.filter(([v])=>a[v]!==-1).map(([v,s])=>a[v]^s);
      if(f.includes(0)&&f.includes(1)) continue;
      if(!q.length) return null;
      if(q.length===1) {
        const [v,s]=q[0]; a[v]=1^f[0]^s; changed=true;
      }
    }
  }
  const R=[];
  for(const c of C) {
    const f=c.filter(([v])=>a[v]!==-1).map(([v,s])=>a[v]^s);
    if(f.includes(0)&&f.includes(1)) continue;
    R.push({pin:f.length?f[0]:null, free:c.filter(([v])=>a[v]===-1)});
  }
  const adj=R.map(()=>[]), pin=R.map(c=>c.pin);
  const edges=[], occ=Array.from(a,()=>[]);
  for(let i=0;i<R.length;i++) for(const [v,s] of R[i].free) occ[v].push([i,s]);
  function add(l,r,v=-1,s=0,t=0) {
    adj[l].push(edges.length);adj[r].push(edges.length);edges.push({l,r,v,s,t});
  }
  for(let v=0;v<occ.length;v++) {
    const o=occ[v]; if(o.length>2) return 'outside';
    if(!o.length) continue;
    const [l,s]=o[0];
    if(o.length===1) {const r=adj.length;adj.push([]);pin.push(null);add(l,r,v,s,0);}
    else {const [r,t]=o[1];add(l,r,v,s,t);}
  }
  const root=adj.length;adj.push([]);
  for(let u=0;u<root;u++) if(adj[u].length&1) add(u,root);
  const used=edges.map(()=>false);
  function tour(start) {
    const es=[],vs=[],stack=[[start,-1]];
    while(stack.length){
      const [u,b]=stack.at(-1); let j;
      do {j=adj[u].pop()} while(j!==undefined && used[j]);
      if(j===undefined){vs.push(u);es.push(b);stack.pop();}
      else {used[j]=true; const e=edges[j]; stack.push([e.l===u?e.r:e.l,j]);}
    }
    vs.reverse();es.reverse();
    let b=0;
    function sign(e,u){return e.l===u?e.s:e.t;}
    for(let k=1;k<es.length;k++){
      const e=edges[es[k]], u=vs[k-1];
      if(k===1) b=(start===root?0:1^pin[start])^sign(e,u);
      else if(u===root) b=0;
      else {const p=edges[es[k-1]]; b=b^sign(p,u)^1^sign(e,u);}
      if(e.v>=0)a[e.v]=b;
    }
  }
  if(adj[root].length) tour(root);
  for(let i=0;i<root;i++) if(adj[i].some(j=>!used[j])) tour(i);
  return a.map(x=>Math.max(0,x));
}
function check(C,a) {
  return C.every(c=>{const z=c.map(([v,s])=>a[v]^s);return z.includes(0)&&z.includes(1);});
}
function brute(C,a,i=0) {
  if(i===a.length)return check(C,a);
  if(a[i]!==-1)return brute(C,a,i+1);
  for(let b=0;b<2;b++){a[i]=b; if(brute(C,a,i+1)){a[i]=-1;return true;}}
  a[i]=-1;return false;
}
let seed=20261212;
function pick(n){seed=(Math.imul(seed,1664525)+1013904223)>>>0;return (seed>>>8)%n;}
let checked=0, infeasible=0, signed=0, graphChecked=0;
function verify(C,a,graph){
  const b=solve(C,a);
  if(b==='outside')return;
  const good=brute(C,a);
  if(good!==(b!==null) || (b&&(!check(C,b)||a.some((x,i)=>x!==-1&&x!==b[i]))))throw Error(JSON.stringify({C,a,b}));
  checked++;if(!good)infeasible++;if(graph)graphChecked++;else signed++;
}
for(let trial=0;trial<25000;trial++){
  const n=3+pick(8), val=Array.from({length:n},()=>{const r=pick(4);return r<2?-1:r-2});
  const occ=val.map(()=>0), C=[];
  for(let m=pick(22);m--;){
    const S=[];
    for(let j=0;j<3;j++){
      const choices=occ.map((_,i)=>i).filter(i=>!S.includes(i)&&(val[i]!==-1||occ[i]<2));
      if(!choices.length)break; S.push(choices[pick(choices.length)]);
    }
    if(S.length===3){S.forEach(i=>occ[i]++);C.push(S.map(i=>[i,pick(2)]));}
  }
  verify(C,val,false);
}
const ids=Array.from({length:5},()=>Array(5));let n=0;
for(let i=0;i<5;i++)for(let j=i+1;j<5;j++)ids[i][j]=n++;
for(let p=0;p<(1<<20);p++){
  const val=Array.from({length:10},(_,i)=>((p>>(2*i))&3)-2);
  const C=[];
  for(let i=0;i<5;i++)for(let j=i+1;j<5;j++)for(let k=j+1;k<5;k++){
    const q=[ids[i][j],ids[i][k],ids[j][k]];
    if(q.every(v=>val[v]>=-1))C.push(q.map(v=>[v,0]));
  }
  const occ=val.map(()=>0);
  for(const c of C)for(const [v] of c) occ[v]++;
  if(occ.some((d,v)=>d>2&&val[v]===-1))continue;
  verify(C,val.map(v=>Math.max(v,0)*(v!==-1)-(v===-1)),true);
}
console.log({checked,infeasible,signed,graphChecked});
