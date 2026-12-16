// Exact exhaust of A-bank assignments in the 26-cell negative core.
const perms=[];
for(let a=0;a<4;a++)for(let b=0;b<4;b++)for(let c=0;c<4;c++)for(let d=0;d<4;d++)
  if(new Set([a,b,c,d]).size===4)perms.push([a,b,c,d]);
const stats={layouts:0,xyPlacements:0,testedBorders:0,localAChoices:0,validAPatterns:0};
const grid=Array.from({length:16},(_,i)=>[i>>2,i&3]);
const distinctLines=(u,v)=>u[0]!==v[0]&&u[1]!==v[1];
for(const px of perms)for(const py of perms){
  if(px.some((c,i)=>c===py[i]))continue;
  stats.layouts++;
  const X=px.map((c,r)=>[r,c]),Y=py.map((c,r)=>[r,c]);
  const Z=grid.filter(([r,c])=>c!==px[r]&&c!==py[r]);
  const edges=[];
  for(let i=0;i<4;i++)for(let j=0;j<4;j++)if(distinctLines(X[i],Y[j]))
    edges.push([i,j,Z.map((z,k)=>distinctLines(X[i],z)&&distinctLines(Y[j],z)?k:-1).filter(k=>k>=0)]);
  if(edges.length!==8)throw Error('XY degree');
  const ex=Array.from({length:4},()=>[]),ey=Array.from({length:4},()=>[]);
  for(let l=0;l<8;l++){ex[edges[l][0]].push(l);ey[edges[l][1]].push(l);}
  const xp=[],yp=[];
  for(const [a,b] of ex){xp[a]=b;xp[b]=a;}
  for(const [a,b] of ey){yp[a]=b;yp[b]=a;}
  const at=Array(8).fill(-1);
  const BX=perms.filter(b=>b.every((v,i)=>v!==i&&v!==px[i]));
  const AY=perms.filter(a=>a.every((v,i)=>v!==i&&v!==py[i]));
  function countA(b,a){
    stats.testedBorders++;
    const choices=[];
    for(let i=0;i<4;i++){
      const [u,v]=ex[i],labs=[0,1,2,3].filter(l=>l!==b[i]&&l!==px[i]);
      const pair=[];
      for(let t=0;t<2;t++){
        const s=labs[t],w=labs[1-t];
        if(s!==Z[at[u]][1]&&w!==Z[at[v]][1]&&s!==a[edges[u][1]]&&w!==a[edges[v][1]])pair.push([s,w]);
      }
      if(!pair.length)return;
      choices.push(pair);
    }
    stats.localAChoices++;
    const labels=[];
    function visit(i){
      if(i===4){
        for(let l=0;l<8;l++){
          if(labels[l]===labels[yp[l]])return;
          for(let j=0;j<l;j++)if(labels[j]===labels[l]&&!distinctLines(Z[at[j]],Z[at[l]]))return;
        }
        stats.validAPatterns++;return;
      }
      const [u,v]=ex[i];
      for(const [s,w] of choices[i]){labels[u]=s;labels[v]=w;visit(i+1);}
    }
    visit(0);
  }
  function back(used,num){
    if(num===8){
      stats.xyPlacements++;
      for(const b of BX)for(const a of AY)countA(b,a);
      return;
    }
    let best=-1,win=null;
    for(let e=0;e<8;e++)if(at[e]<0){
      const trial=edges[e][2].filter(k=>!(used>>k&1)&&[xp[e],yp[e]].every(t=>at[t]<0||distinctLines(Z[at[t]],Z[k])));
      if(!trial.length)return;
      if(!win||trial.length<win.length){best=e;win=trial;}
    }
    for(const k of win){at[best]=k;back(used|(1<<k),num+1);at[best]=-1;}
  }
  back(0,0);
}
const want={layouts:216,xyPlacements:144,testedBorders:1680,localAChoices:522,validAPatterns:0};
if(Object.keys(want).some(k=>want[k]!==stats[k]))throw Error(JSON.stringify(stats));
console.log(JSON.stringify(stats));
