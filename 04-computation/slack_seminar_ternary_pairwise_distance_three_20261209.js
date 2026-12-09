function wt(x) { let n=0; for (;x;x&=x-1) n++; return n; }
function cuts(r,E) {
  return Array.from({length:1<<(r-1)},(_,u)=>E.reduce((z,[a,b],j)=>z|((((u>>a)^(u>>b))&1)<<j),0));
}
function census(degrees) {
  const r=degrees.length, E=[], pairs=[];
  for(let i=0;i<r;i++) for(let j=i+1;j<r;j++) pairs.push([i,j]);
  let graphs=0, connected=0, best=0; let example;
  function rec(k) {
    if(k===pairs.length) {
      if(degrees.some(Boolean))return;
      graphs++; const C=cuts(r,E);
      if(C.slice(1).some(x=>wt(x)<3))return;
      connected++;
      const parent=Array.from({length:r},(_,i)=>i), root=i=>i===parent[i]?i:parent[i]=root(parent[i]), extra=[];
      E.forEach(([a,b],j)=>{if(root(a)!==root(b))parent[root(a)]=root(b);else extra.push(j);});
      for(let i=0;i<1<<extra.length;i++) {
        let m=0; extra.forEach((j,k)=>{if((i>>k)&1)m|=1<<j;});
        const f=Math.min(...C.map(x=>wt(x^m)));
        if(f>best){best=f;example={E:E.slice(),negative:extra.filter((_,k)=>(i>>k)&1)};}
      }
      return;
    }
    const [a,b]=pairs[k],limit=Math.min(degrees[a],degrees[b]);
    for(let z=0;z<=limit;z++){
      if(z){degrees[a]--;degrees[b]--;E.push(pairs[k]);}
      if((k+1===pairs.length||pairs[k+1][0]!==a)&&degrees[a]!==0)continue;
      rec(k+1);
    }
    for(let z=0;z<limit;z++){degrees[a]++;degrees[b]++;E.pop();}
  }
  rec(0); return {graphs,connected,best,example};
}
function verify(r,edges,negative){
 const E=edges.split(',').map(p=>[Number(p[0]),Number(p[1])]), C=cuts(r,E);
 const m=negative.reduce((x,j)=>x|(1<<j),0);
 return [Math.min(...C.slice(1).map(wt)),Math.min(...C.map(x=>wt(x^m)))];
}
const a=census([4,3,3,3,3]), b=census([3,3,3,3,3,3]);
if([a.graphs,a.connected,a.best,b.graphs,b.connected,b.best].join()!=="72,15,2,760,70,2")throw Error("census");
for(const [r,E,N] of [
 [7,"01,02,24,25,46,01,15,36,34,03,56",[2,4,5,10]],
 [8,"56,02,12,14,37,05,45,27,07,13,46,36",[1,2,3,10,11]],
 [9,"34,02,06,05,27,48,68,17,35,26,45,01,18,37",[2,4,5,7,10,11,12]]
]) if(verify(r,E,N).join()!=="3,3") throw Error("witness "+r);
console.log(JSON.stringify({a,b,witnessRanks:[7,8,9]}));
