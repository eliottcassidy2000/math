// Run with node replay.mjs. Doubled coordinates, no floating-point geometry.
import assert from 'node:assert/strict';
const mod=(x,m)=>(x%m+m)%m;
const sizes=[1,3,21,55].map(n=>{
  const roots=[];
  for(let d=1;d*d<=n;d++) if(n%(d*d)===0) {
    const m=n/(d*d);
    for(let r=0;r<m;r++) if(!mod(r*r+r-1,m)) roots.push([d,m,r]);
  }
  return roots;
});
assert.deepEqual(sizes,[[[1,1,0]],[],[],[[1,55,7],[1,55,47]]]);
function torus(a,b,c) {
  const canon=([x,y])=>{ const q=Math.floor(y/(2*c)); return [mod(x-2*q*b,2*a),y-2*q*c].join(','); };
  const faces=new Set(), edges=new Map(), vertices=new Set(), links=new Map();
  for(let y=0;y<c;y++) for(let x=0;x<a;x++) {
    const center=[2*x+1,2*y+1], p=[[2*x,2*y],[2*x+2,2*y],[2*x+2,2*y+2],[2*x,2*y+2]];
    for(let j=0;j<4;j++) {
      const t=[center,p[j],p[(j+1)%4]].map(canon);
      assert.equal(new Set(t).size,3);
      const f=[...t].sort().join(';'); assert(!faces.has(f)); faces.add(f);
      for(let i=0;i<3;i++) {
        const v=t[i],u=t[(i+1)%3],w=t[(i+2)%3];
        vertices.add(v);
        const e=[v,u].sort().join(';'), old=edges.get(e)||[0,0];
        edges.set(e,[old[0]+1,old[1]+(v<u?1:-1)]);
        if(!links.has(v)) links.set(v,new Map());
        const l=links.get(v);
        for(const [end,other] of [[u,w],[w,u]]) {
          if(!l.has(end)) l.set(end,new Set());
          l.get(end).add(other);
        }
      }
    }
  }
  assert([...edges.values()].every(([n,sign])=>n===2&&sign===0));
  for(const l of links.values()) {
    assert([...l.values()].every(adj=>adj.size===2));
    const stack=[l.keys().next().value], seen=new Set();
    while(stack.length){ const s=stack.pop(); if(seen.has(s))continue; seen.add(s); stack.push(...l.get(s)); }
    assert.equal(seen.size,l.size);
  }
  return {canon,faces,f:[vertices.size,edges.size,faces.size]};
}
const C=torus(55,22,11), A=torus(55,7,1), B=torus(55,47,1);
assert.deepEqual([C.f,A.f,B.f],[[1210,3630,2420],[110,330,220],[110,330,220]]);
const id=([x,y])=>[x,y], J=([x,y])=>[-y,x], negJ=([x,y])=>[y,-x], neg=([x,y])=>[-x,-y];
function image(s,T,map){
  return s.split(';').map(t=>T.canon(map(t.split(',').map(Number)))).sort().join(';');
}
for(const [from,to,map,deg] of [[C,A,id,11],[C,B,id,11],[A,B,J,1],[C,C,J,1],[C,C,negJ,1]]) {
  const multiplicities=new Map();
  for(const f of from.faces){const g=image(f,to,map); assert(to.faces.has(g)); multiplicities.set(g,1+(multiplicities.get(g)||0));}
  assert.equal(multiplicities.size,to.faces.size);
  assert([...multiplicities.values()].every(x=>x===deg));
}
for(const f of C.faces){
  assert.equal(image(image(f,C,J),C,negJ),f);
  assert.equal(image(image(f,C,J),C,J),image(f,C,neg));
  assert.notEqual(image(f,C,neg),f);
}
let x=0,y=1;
for(let k=1;k<=10;k++){[x,y]=[y,mod(x+y,55)];assert.equal(x===0,k===10);}
assert.equal(y,34);
console.log('Verified slopes, oriented vertex links, both 11-sheet projections, all signed face matches, and scalar clock.');
