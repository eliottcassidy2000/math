"use strict";
const assert=(x,m)=>{if(!x) throw Error(m);};
function scan(n){
  const a=i=>n-1-i, pairs=[], idx=Array.from({length:n},()=>Array(n));
  for(let i=0;i<n;i++)for(let j=i+1;j<n;j++){idx[i][j]=idx[j][i]=pairs.length;pairs.push([i,j]);}
  const masks=pairs.map(([i,j])=>1<<idx[a(i)][a(j)]), roots=masks.map((b,i)=>Math.min(i,31-Math.clz32(b)));
  const reps=[...new Set(roots)], N=1<<n, all=N-1;
  const paths=Array.from({length:N},()=>new Int32Array(n));
  const cycles=[];
  function gen(p,s,ones,zeros){
    if(p.length>=3 && p.length%2){
      let bit=1<<idx[p[0]][p.at(-1)];
      cycles.push([s,ones,zeros|bit]);
    }
    for(let j=p[0]+1;j<n;j++)if(!(s>>j&1)){
      let i=p.at(-1), b=1<<idx[i][j];p.push(j);
      gen(p,s|1<<j,ones|(i<j?b:0),zeros|(i>j?b:0));p.pop();
    }
  }
  for(let i=0;i<n;i++)gen([i],1<<i,0,0);
  function refl(b){let r=0;for(let i=0;i<pairs.length;i++)if(b>>i&1)r|=masks[i];return r;}
  function rv(s){let b=0;for(let i=0;i<n;i++)if(s>>i&1)b|=1<<a(i);return b;}
  const ix=new Map(cycles.map(([v,o,z],i)=>[v+","+o+","+z,i]));
  const invol=cycles.map(([v,o,z])=>ix.get([rv(v),refl(o),refl(z)].join(",")));
  assert(invol.every((j,i)=>invol[j]===i),"cycle involution");
  const seen=new Map(), hist={}; let example;
  for(let mask=0;mask<1<<reps.length;mask++){
    let t=0;for(let i=0;i<pairs.length;i++)if(mask>>reps.indexOf(roots[i])&1)t|=1<<i;
    for(const r of paths)r.fill(0);
    for(let i=0;i<n;i++)paths[1<<i][i]=1;
    for(let s=1;s<N;s++)for(let i=0;i<n;i++) if(s>>i&1)
      for(let j=0;j<n;j++)if(!(s>>j&1)&&((t>>idx[i][j]&1)===(i<j?1:0)))paths[s|1<<j][j]+=paths[s][i];
    let H=paths[all].reduce((x,y)=>x+y,0);
    const valid=[];
    for(let i=0;i<cycles.length;i++){
      const [v,o,z]=cycles[i]; if((t&o)===o&&!(t&z)) valid.push(i);
    }
    const F=valid.filter(i=>i===invol[i]), O=valid.filter(i=>i<invol[i]), J=O.filter(i=>!(cycles[i][0]&cycles[invol[i]][0]));
    let K=0,P=0;
    for(let i of F)for(let j of J) if(!(cycles[i][0]&(cycles[j][0]|cycles[invol[j]][0])))K++;
    for(let i=0;i<valid.length;i++)for(let j=i+1;j<valid.length;j++)if(!(cycles[valid[i]][0]&cycles[valid[j]][0]))P++;
    assert((P-J.length)%2===0,"paired packs");
    const R=(P-J.length)/2, b=1+2*F.length+4*(O.length+J.length)+8*(R+K);
    assert(((H-b)&15)===0,"mod16");
    const key=[F.length,O.length,J.length].join(",");const rec={t,H,R,K};
    if(!example&&seen.has(key)&&((H-seen.get(key).H)&15))example=[key,seen.get(key),rec];
    if(n===8&&example)break;
    if(!seen.has(key))seen.set(key,rec);
    hist[H%16]=(hist[H%16]??0)+1;
  }
  if(n===7)assert(example[1].H===85&&example[2].H===77,'odd-order witness');
  if(n===8)assert(example[1].H===57&&example[2].H===33,'even-order witness');
  console.log(JSON.stringify({n,scannedAll:n<8,boardsAvailable:1<<reps.length,hist,example}));
}
for(let n=3;n<=8;n++)scan(n);
