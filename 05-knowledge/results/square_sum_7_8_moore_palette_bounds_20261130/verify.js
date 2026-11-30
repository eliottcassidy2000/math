const assert=require("node:assert/strict");
const r=n=>Array.from({length:n},(_,i)=>i);
const pal=n=>[...new Set(r(n).map(x=>x*x%n))].sort((a,b)=>a-b);
assert.deepEqual(pal(7),[0,1,2,4]);
assert.deepEqual(pal(8),[0,1,4]);
assert.equal(pal(56).length,12);
const p=pal(8),diff=new Set(p.flatMap(x=>p.map(y=>(8+x-y)%8)));
assert.deepEqual(r(8).filter(x=>!diff.has(x)),[2,6]);
const A=r(56).map(i=>r(56).filter(j=>i!==j&&[49,64].includes(i+j+2)));
const seen=new Set(), sizes=[];
for(const i of r(56)) if(!seen.has(i)){
 const s=[i];seen.add(i);
 for(const u of s)for(const v of A[u])if(!seen.has(v)){seen.add(v);s.push(v);}
 assert(s.every(v=>A[v].length<=2)); assert.equal(s.reduce((n,v)=>n+A[v].length,0),2*(s.length-1));
 sizes.push(s.length);
}
assert.deepEqual(sizes.sort((a,b)=>a-b),[4,7,7,7,7,8,8,8]);
const upper=[1414214n,2236068n,1847760n,765368n,70654087n], lower=1414213n, d=1000000n;
const [t,u,v,w,z]=upper;
assert(lower*lower<2n*d*d && t*t>2n*d*d && u*u>5n*d*d);
assert(v*v>(2n*d+t)*d && w*w>(2n*d-lower)*d);
assert(z*z>4992n*d*d);
const m=89376n;
assert.deepEqual([
 m-456n*(224n*d+45n*t)/(2n*d),
 m-399n*(205n*d+15n*u)/(2n*d),
 m-399n*(112n*d+15n*(t+v+w))/(2n*d),
 m-57n*(14n*96n*d+105n*z+12n*d)/(28n*d)
],[23795n,41788n,54981n,71514n]);
for(const [a,b,dd] of [[7,8,54],[8,7,36]]){
 const residue=8*57*(a-1)%15;
 assert.equal(residue*(15-residue),dd);
 assert.equal(b*dd/4,[108,63][a-7]);
}
console.log("Square reflection rails and exact spectral-bound arithmetic passed");