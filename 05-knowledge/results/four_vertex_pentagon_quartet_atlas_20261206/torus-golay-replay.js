"use strict";
const assert=(ok)=>{if(!ok)throw Error("check failed")};
const mod=(x,p)=>(x%p+p)%p;
function calc(p){
  const sq=new Set(Array.from({length:p-1},(_,i)=>mod((i+1)**2,p)));
  const d=Array.from({length:p-1},(_,i)=>i+1).find(x=>!sq.has(x));
  const inv=x=>Array.from({length:p-1},(_,i)=>i+1).find(y=>mod(x*y,p)===1);
  const seen=new Set(), N=[], T=[];
  for(let f=0;f<2;f++)for(let a=0;a<p;a++)for(let b=0;b<p;b++){
    if(!a&&!b)continue;
    const det=mod((f?-1:1)*(a*a-d*b*b),p);if(!sq.has(det))continue;
    const P=Array.from({length:p+1},(_,x)=>{
      const s=f?-1:1;
      if(x===p)return b?mod(a*inv(b),p):p;
      const t=mod(b*x+s*a,p);
      return t?mod((a*x+s*d*b)*inv(t),p):p;
    });
    const k=P.join(",");if(seen.has(k))continue;seen.add(k);N.push(P);if(!f)T.push(P);
  }
  const comp=(P,Q)=>P.map(x=>Q[x]), eq=(P,Q)=>""+P===""+Q, id=Array.from({length:p+1},(_,i)=>i);
  function ord(P){let j=1,Q=P;while(!eq(Q,id)){Q=comp(Q,P);j++;}return j;}
  function cyc(P){let s=new Set(),O=[];for(let i=0;i<=p;i++)if(!s.has(i)){const M=[];let j=i;do{M.push(j);s.add(j);j=P[j];}while(j!==i);O.push(M);}return O;}
  const sizes=Array.from(new Set(id.map(i=>Array.from(new Set(N.map(P=>P[i]))).sort((a,b)=>a-b).join(",")))).map(x=>x.split(",").length);
  assert(N.length===p+1&&T.length===(p+1)/2);
  const rot=T.find(P=>ord(P)===4);let golay;
  if(rot){
    let C=new Set([0]);for(let k=0;k<p;k++){let mask=1<<p;for(const r of sq)mask|=1<<mod(k+r,p);for(const x of [...C])C.add(x^mask);}
    assert(C.size===4096);
    function translate(mask,P){let b=0;for(let i=0;i<=p;i++)if(mask>>i&1)b|=1<<P[i];return b;}
    for(const P of N)for(const c of C)assert(C.has(translate(c,P)));
    const O=cyc(rot), masks=O.map(L=>L.reduce((x,j)=>x|(1<<j),0));let octads=[];
    for(let i=0;i<masks.length;i++)for(let j=i+1;j<masks.length;j++)if(C.has(masks[i]|masks[j]))octads.push([i,j]);
    const fixed=[...C].filter(c=>translate(c,rot)===c); const weights={}; for(const c of fixed){const w=c.toString(2).replace(/0/g,'').length;weights[w]=(weights[w]??0)+1;} const anti=[...C].filter(c=>translate(c,rot)===(c^((1<<24)-1)));const half=[...C].filter(c=>c.toString(2).replace(/0/g,'').length===12&&translate(c,comp(rot,rot))===c);assert(anti.length===8&&half.length===32);golay={octads,cycles:O,fixedCount:fixed.length,weights,complementedDodecads:anti.length,example:anti[0].toString(16),halfTurnFixedDodecads:half.length};
  }
  return {p,d,sizes,involFix:[...new Set(N.filter(P=>ord(P)===2).map(P=>P.filter((x,i)=>x===i).length))],rotations:[...new Set(T.map(ord))].sort((a,b)=>a-b),golay}
}
const results=[calc(13),calc(23)];const [a,b]=results;assert(''+a.sizes==='7,7'&&''+a.involFix==='2'&&''+a.rotations==='1,7');assert(''+b.sizes==='24'&&''+b.involFix==='0'&&b.golay.fixedCount===8&&b.golay.octads.length===3);assert(new Set(b.golay.octads.flat()).size===6);globalThis.results=results;if(typeof console!=="undefined")console.log(JSON.stringify(results,null,2));
