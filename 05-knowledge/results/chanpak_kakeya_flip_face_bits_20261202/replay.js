"use strict";
function assert(x, msg) { if (!x) throw Error(msg); }
const val = x => x ? 31-Math.clz32(Math.abs(x)&-Math.abs(x)) : Infinity;
function run(n) {
  const es=[], id=Array.from({length:n},()=>Array(n));
  for(let i=0;i<n;i++) for(let j=i+1;j<n;j++) { id[i][j]=id[j][i]=es.length; es.push([i,j]); }
  const m=es.length,N=1<<m,h=new Int32Array(N),c=new Int32Array(N);
  // Enumerate permutations once: each path/cycle extends to a subcube.
  function walk(p,used,ones,zeros){
    if(p.length===n){
      let free=(N-1)^(ones|zeros);
      for(let t=free;;t=(t-1)&free){h[ones|t]++; if(!t)break;}
      if(p[0]===0){
        let bit=1<<id[0][p[n-1]];
        if(!(ones&bit)){free=(N-1)^(ones|zeros|bit);
          for(let t=free;;t=(t-1)&free){c[ones|t]++;if(!t)break;}}
      }
      return;
    }
    for(let j=0;j<n;j++)if(!(used>>j&1)){
      const i=p.at(-1), b=i===undefined?0:1<<id[i][j];
      p.push(j);walk(p,used|1<<j,ones|(i<j?b:0),zeros|(i>j?b:0));p.pop();
    }
  }
  walk([],0,0,0);
  for(const a of [h,c])for(let j=0;j<m;j++)for(let s=0;s<N;s++)if(s>>j&1)a[s]-=a[s^(1<<j)];
  const dH=Array.from(h,val),dC=Array.from(c,val),bits=x=>x.toString(2).replace(/0/g,"").length;
  // A subset difference ranges over a polynomial with all of these coefficients.
  for(const d of [dH,dC])for(let j=0;j<m;j++)for(let s=0;s<N;s++)if(!(s>>j&1))d[s]=Math.min(d[s],d[s|1<<j]);
  const histH={},histC={};
  for(let s=1;s<N;s++){
    const deg=Array(n).fill(0), adj=Array.from({length:n},()=>[]);
    es.forEach(([i,j],k)=>{if(s>>k&1){adj[i].push(j);adj[j].push(i);deg[i]++;deg[j]++;}});
    const seen=new Set(),components=[];
    for(let i=0;i<n;i++)if(!seen.has(i)){
      const todo=[i];seen.add(i);let size=0,sum=0;
      while(todo.length){let j=todo.pop();size++;sum+=deg[j];for(const k of adj[j])if(!seen.has(k)){seen.add(k);todo.push(k);}}
      components.push([size,sum/2]);
    }
    const forest=Math.max(...deg)<=2&&components.every(([a,b])=>b===a-1);
    const v=deg.filter(Boolean).length, ell=n-(n%2===0?1:0);
    const cycle=components.length===1&&deg.every(i=>i===2);
    const expH=forest?(v<=ell?1:components.some(([a])=>a%2)?2:Infinity):Infinity;
    const expC=forest?0:cycle&&n%2===0?1:Infinity;
    assert(dH[s]===expH, "H "+[n,s,dH[s],expH]);
    assert(dC[s]===expC, "C "+[n,s,dC[s],expC]);
    if(expH===1 && bits(s)===ell-1)assert(Math.abs(h[s])===2,"top H");
    if(expH===2 && bits(s)===n-2)assert(Math.abs(h[s])===4,"top two-cycle H");
    if(cycle&&n%2===0)assert(Math.abs(c[s])===2,"top C");
    histH[expH]=(histH[expH]??0)+1;histC[expC]=(histC[expC]??0)+1;
  }
  console.log(n,JSON.stringify(histH),JSON.stringify(histC));
}
for(let n=3;n<=6;n++)run(n);
