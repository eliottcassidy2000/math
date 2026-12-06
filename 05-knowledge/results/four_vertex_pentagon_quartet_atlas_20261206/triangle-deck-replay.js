const assert=(x)=>{if(!x)throw Error("check failed")};
function combinations(n,k,start=0){if(!k)return [[]];const R=[];for(let i=start;i<=n-k;i++)for(const z of combinations(n,k-1,i+1))R.push([i,...z]);return R;}
const pairs=combinations(6,2), triples=combinations(6,3), quads=combinations(6,4), ms=z=>z.reduce((m,x)=>m|1<<x,0), tm=triples.map(ms), qm=quads.map(ms), ix=qm.map(q=>tm.map((m,i)=>(q&m)===m?i:-1).filter(i=>i>=0));
const perms=(s)=>s.length===0?[[]]:s.flatMap((x,i)=>perms(s.filter((_,j)=>i!==j)).map(z=>[x,...z]));
const words=perms([0,1,2,3,4,5]);
const compare=new Map(), d=new Uint16Array(64*6), a=new Uint8Array(36);
let collision=0, checksum=0, fullCyclesAmbiguity=0;
for(let mask=0;mask<32768;mask++){
  pairs.forEach(([u,v],i)=>{a[6*v+u]=(mask>>i)&1;a[6*u+v]=1-a[6*v+u]});
  const cyc=triples.map(([u,v,w])=>a[6*u+v]===a[6*v+w]&&a[6*v+w]===a[6*w+u]?1:0);
  const tri=cyc.reduce((s,b,i)=>s+(b<<i),0), key=ix.map(L=>L.reduce((k,i)=>k+cyc[i],0)).join("");
  d.fill(0);
  for(let i=0;i<6;i++)d[(1<<i)*6+i]=1;
  for(let S=1;S<64;S++)for(let i=0;i<6;i++)if((S&(1<<i))&&d[S*6+i])for(let j=0;j<6;j++)if(!(S&(1<<j))&&a[6*i+j])d[(S|(1<<j))*6+j]+=d[S*6+i];
  const h=d.slice(378).reduce((s,v)=>s+v,0);
  let brute=0, c6=0;
  for(const w of words){let j=1;for(;j<6&&a[6*w[j-1]+w[j]];j++);if(j===6){brute++;if(w[0]===0&&a[6*w[5]])c6++;}}
  assert(h===brute);checksum+=h;
  if(!compare.has(key))compare.set(key,{h,tri,c6});
  else{const t=compare.get(key);assert(h===t.h);if(t.tri!==tri&&!t.mixed){t.mixed=true;collision++;}if(t.c6!==c6&&!t.cmix){t.cmix=true;fullCyclesAmbiguity++;}}
}
assert(compare.size===8143&&checksum===737280&&collision===420);
const T=combinations(7,3).map(ms), Q=combinations(7,4).map(ms), pc=x=>x?1+pc(x&(x-1)):0, w=[-3,1,-1,3];
for(const i of T)for(const j of T)assert(Q.reduce((s,q)=>s+((q&j)===j?w[pc(q&i)]:0),0)===(i===j?12:0));
globalThis.out={decks:compare.size,checksum,collision,fullCyclesAmbiguity};
function sparse(n, val){
  const key=a=>a.slice().sort((x,y)=>x-y).join(",");
  const cards=new Set(), h=new Map();
  function read(a){cards.add(key(a)); return combinations(4,3).reduce((s,j)=>s+val(key(j.map(i=>a[i]))),0);}
  const put=(a,v)=>h.set(key(a),v), get=(a)=>h.get(key(a));
  const TS=combinations(7,3), QS=combinations(7,4);
  for(const A of TS)put(A,QS.reduce((s,Q)=>s+w[Q.filter(v=>A.includes(v)).length]*read(Q),0)/12);
  for(let v=7;v<n;v++){
    const pair=new Map(), pput=(i,j,z)=>pair.set(key([i,j]),z), pg=(i,j)=>pair.get(key([i,j]));
    function eq(i,j,k){return read([v,i,j,k])-get([i,j,k]);}
    const ps=combinations(5,2), ts=combinations(5,3);
    const b=[2,-1,2];
    for(const A of ps)pput(...A,ts.reduce((s,R)=>s+b[R.filter(u=>A.includes(u)).length]*eq(...R),0)/6);
    for(let x=5;x<v;x++){
      const y=(i,j)=>eq(x,i,j)-pg(i,j);
      const a=y(0,1), b=y(0,2), c=y(1,2);
      let h0=(a+b-c)/2; pput(x,0,h0);pput(x,1,a-h0);pput(x,2,b-h0);
      for(let z=3;z<x;z++)pput(x,z,y(0,z)-h0);
    }
    for(const [i,j] of combinations(v,2))put([v,i,j],pg(i,j));
  }
  assert(cards.size===combinations(n,3).length);
  for(const A of combinations(n,3))assert(get(A)===val(key(A)));
}
let seed=13;for(const n of [7,8,9,14,20]){
  const vals=new Map(combinations(n,3).map(A=>{seed=(Math.imul(1664525,seed)+1013904223)>>>0;return [A.join(","),(seed>>>24)-128]}));
  sparse(n,k=>vals.get(k));
}
if(typeof console!=='undefined')console.log(JSON.stringify(globalThis.out));

