// Exact full enumeration of adjacent-twin extensions, up to five link vertices.
for (let n=0;n<=5;n++){
  const edges=[], mons=[];
  const m=Array.from({length:n},()=>Array(n));
  for(let u=0;u<n;u++)for(let v=u+1;v<n;v++){m[u][v]=edges.length;edges.push([u,v]);}
  for(let u=0;u<n;u++)for(let v=u+1;v<n;v++)for(let w=v+1;w<n;w++)mons.push([m[u][v],m[u][w],m[v][w]]);
  let valid=0, tests=0, failed=0;
  for(let k=0;k<3**edges.length;k++){
    let q=k; const e=edges.map(()=>{const d=q%3; q=Math.floor(q/3);return d;});
    if(mons.some(([i,j,h])=>e[i]!==0&&e[i]===e[j]&&e[j]===e[h]))continue;
    valid++;
    for(let twin=1;twin<=2;twin++){
      const opp=3-twin, S=new Set(Array.from({length:n},(_,i)=>i));
      for(let i=0;i<edges.length;i++)if(e[i]===opp)for(const v of edges[i])S.delete(v);
      let predicted=0;
      for(let z=0;z<2**n;z++){
        if([...Array(n).keys()].some(v=>((z>>v)&1)&&!S.has(v)))continue;
        const adj=Array.from({length:n},()=>[]), color=Array(n).fill(-1);let good=true,components=0;
        for(let i=0;i<edges.length;i++)if(e[i]){
          const [u,v]=edges[i]; if((z>>u&1)||(z>>v&1))continue; adj[u].push(v);adj[v].push(u);
        }
        for(let v=0;v<n;v++)if(!(z>>v&1)&&color[v]<0){
          components++; color[v]=0; const todo=[v];
          for(const u of todo)for(const w of adj[u]){
            if(color[w]<0){color[w]=1-color[u];todo.push(w);}
            else if(color[w]===color[u])good=false;
          }
        }
        if(good)predicted+=2**components;
      }
      let count=0;
      for(let a=0;a<2**n;a++)for(let b=0;b<2**n;b++){
        const tt=twin-1;
        if(Array.from({length:n},(_,v)=>v).some(v=>(a>>v&1)===tt&&(b>>v&1)===tt))continue;
        if(edges.some(([u,v],i)=>e[i]&&[a,b].some(t=>(t>>u&1)===e[i]-1&&(t>>v&1)===e[i]-1)))continue;
        count++;
      }
      if(predicted!==count)throw Error(JSON.stringify({n,k,twin,predicted,count}));
      tests++;if(count===0)failed++;
    }
  }
  console.log({n,valid,tests,failed});
}
