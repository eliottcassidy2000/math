'use strict';
// Checks binary insertion, rooted routing, and the triangle-flux identity through n=6.
function verify(ok) { if (!ok) throw Error("failed"); }
function insert(path,v,E,l=-1) {
  let r=path.length;
  while(r-l>1) { const m=(r+l)>>1; if(E[path[m]][v]) l=m; else r=m; }
  path.splice(r,0,v);
}
function parents(V,E,root) {
  const order=[root], par=new Map([[root,-1]]);
  for(let i=0;i<order.length;i++) for(const v of V)
    if(!par.has(v)&&E[order[i]][v]) { par.set(v,order[i]); order.push(v); }
  return {order,par};
}
function paths(V,E) {
  const out=[];
  function dfs(p,rem) {
    if(!rem.length) {out.push(p);return;}
    rem.forEach((v,i)=>{if(!p.length||E[p.at(-1)][v])
      dfs([...p,v],rem.filter((_,j)=>i!==j));});
  }
  dfs([],V);return out;
}
function uses(P,u,w) {
  return P.reduce((sum,p)=>{const k=p.indexOf(u);return sum+Number(k>=0&&p[k+1]===w);},0);
}
function good(p,E){return new Set(p).size===p.length&&p.every((v,i)=>i===0||E[p[i-1]][v]);}
let tournaments=0, roots=0, yes=0, no=0, defects=0, triangles=0;
for(let n=1;n<=6;n++) {
  const V=Array.from({length:n},(_,i)=>i), pairs=V.flatMap(i=>V.slice(i+1).map(j=>[i,j]));
  for(let z=0;z<2**pairs.length;z++) {
    const E=V.map(()=>Array(n).fill(false));
    pairs.forEach(([i,j],k)=>{ E[i][j]=Boolean((z>>k)&1); E[j][i]=!E[i][j]; });
    const P=paths(V,E), starts=new Set(P.map(p=>p[0]));
    const free=[]; for(const v of V) insert(free,v,E);
    verify(free.length===n&&good(free,E)); tournaments++;
    for(const v of V) {
      roots++;
      const {order,par}=parents(V,E,v);
      verify(starts.has(v)===(order.length===n));
      if(order.length===n) {
        yes++; const p=[v];
        for(const w of order.slice(1)) insert(p,w,E,p.indexOf(par.get(w)));
        verify(p[0]===v&&p.length===n&&good(p,E));
      } else {
        no++;const A=new Set(order);
        verify(order.every(u=>V.every(w=>A.has(w)||E[w][u])));
      }
      const W=V.filter(u=>u!==v), Q=paths(W,E);
      let smooth=0, broken=0;
      for (const u of W) for (const w of W) if(E[u][v]&&E[v][w]&&E[w][u]) {
        triangles++;
        const a=uses(Q,w,u); smooth+=a;
        E[w][u]=false; E[u][w]=true;
        const b=uses(paths(W,E),u,w);broken+=b;
        E[w][u]=true; E[u][w]=false;
        verify((a+b)%2===0);
      }
      const measured=P.filter(p=>{const i=p.indexOf(v);
        return i>0&&i<n-1&&!E[p[i-1]][p[i+1]];
      }).length;
      verify(measured===broken&&P.length===Q.length+smooth+broken);
      defects+=broken;
    }
  }
}
const result={tournaments,roots,yes,no,triangles,defects};
if(typeof console!=="undefined") console.log(JSON.stringify(result));
