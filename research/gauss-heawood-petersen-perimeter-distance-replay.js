// Exact integer minors and binary enumeration; run with node.
const assert = require("node:assert/strict");
function* choose(n,k,s=0,A=[]) {
  if (!k) { yield A; return; }
  for (let i=s;i<=n-k;i++) yield* choose(n,k-1,i+1,[...A,i]);
}
const det=M=>M.length<2?(M[0]?.[0]??1):
  M[0].reduce((s,x,j)=>s+(-1)**j*x*det(M.slice(1).map(r=>r.filter((_,i)=>i!==j))),0);
const gcd=(a,b)=>b?gcd(b,a%b):Math.abs(a);
const H=[[0,0,0,0,-1,1,1,-1,0,1,-1,0,1,-1,-1,1,0,-1,1,0,0,0,0,0,0,0,0,0],[0,-1,1,0,0,1,0,-1,-1,1,0,0,0,0,-1,1,1,-1,0,0,-1,1,0,0,0,0,0,0],[-1,0,0,1,0,1,0,-1,0,1,0,-1,1,-1,0,0,1,-1,0,0,-1,0,1,0,0,0,0,0],[-1,-1,1,1,1,1,-1,-1,0,0,0,0,0,0,0,0,1,0,0,-1,-1,0,0,1,0,0,0,0],[0,0,-1,1,0,0,-1,1,1,-1,1,-1,0,0,1,-1,0,0,0,0,0,0,0,0,-1,1,0,0],[0,-1,0,1,1,0,-1,0,0,-1,1,0,-1,0,1,0,1,0,0,-1,0,0,0,0,-1,0,1,0],[-1,0,0,1,0,1,-1,0,1,0,0,-1,0,-1,1,0,1,0,0,-1,0,0,0,0,-1,0,0,1]];
const Q=[-1,1,1,-1,1,-1,1,-1,1,-1,-1,1];
const ts=[...choose(7,3)].map(t=>t.map(x=>x+1)).filter(([a,b,c])=>(a^b)!==c);
const pairs=[...choose(7,2)].map(t=>t.map(x=>x+1));
const pairCols=pairs.map(e=>ts.map(t=>+e.every(x=>t.includes(x))));
const flags=[];
for (const [a,b] of pairs) if ((a^b)>b) for(const i of [a,b,a^b]) flags.push([i,[a,b,a^b]]);
const flagCols=flags.map(([i,l])=>ts.map(t=>+(t.includes(i)&&t.filter(x=>l.includes(x)).length===2)));
const V=[...choose(5,2)].map(v=>v.reduce((m,i)=>m|1<<i,0));
const E=[...choose(10,2)].filter(([i,j])=>!(V[i]&V[j]));
const Pents=[];
function walk(a){
  if(a.length===5){if(a[1]<a[4]&&!(V[a[0]]&V[a[4]])) Pents.push(a);return;}
  for(let i=a[0]+1;i<10;i++)if(!a.includes(i)&&!(V[i]&V[a.at(-1)]))walk([...a,i]);
}
for(let i=0;i<10;i++)walk([i]);
const petCols=E.map(([i,j])=>Pents.map(a=>+a.some((v,k)=>
  (v===i&&a[(k+1)%5]===j)||(v===j&&a[(k+1)%5]===i))));
const dot=(a,b)=>a.reduce((s,x,i)=>s+x*b[i],0);
for(const h of H) for(const c of [...pairCols,...flagCols])assert.equal(dot(h,c),0);
const free=[18,21,22,23,25,26,27];
for(let i=0;i<7;i++)for(let j=0;j<7;j++)assert.equal(H[i][free[j]],+(i===j));
assert.equal(Pents.length,12);
for(const c of petCols){assert.equal(dot(Q,c),0);assert.equal(dot(Q.map(x=>+(x>0)),c),2);}
const bad=new Set, hist=[];
for(let d=1;d<=4;d++){
  const row=[...choose(7,d)], D={};
  for(const S of choose(28,d)){
    let g=0;
    for(const U of row){
      g=gcd(g,det(U.map(i=>S.map(j=>H[i][j]))));
      if(g===1)break;
    }
    D[g]=(D[g]??0)+1;
    if(d===4&&g===0)bad.add(S.join(","));
  }
  hist.push(D);
}
assert.deepEqual(hist,[{1:28},{1:378},{1:3276},{0:315,1:20160}]);
const GS=[];
for(let a=1;a<8;a++)for(let b=1;b<8;b++)if(a!==b)for(let c=1;c<8;c++)
  if(![a,b,a^b].includes(c)) GS.push(ts.map(t=>ts.findIndex(r=>r.join("")===t.map(i=>
    ((i&1)?a:0)^((i&2)?b:0)^((i&4)?c:0)).sort((x,y)=>x-y).join(""))));
assert.equal(GS.length,168);
const orbits=[];
while(bad.size){
  const S=bad.values().next().value.split(",").map(Number);
  const orb=new Set(GS.map(g=>S.map(i=>g[i]).sort((a,b)=>a-b).join(",")));
  const reps=ts.filter((_,i)=>S.includes(i)).map(t=>t.join(""));
  orbits.push([orb.size,reps]);
  for(const s of orb) assert(bad.delete(s));
  let w;
  for(const U of choose(7,3)){
    const W=S.map((_,k)=>(-1)**k*det(U.map(i=>S.filter((_,j)=>j!==k).map(j=>H[i][j]))));
    const g=W.reduce(gcd,0);
    if(g){w=W.map(x=>x/g);break;}
  }
  assert(w.every(x=>Math.abs(x)===1));
  for(const h of H)assert.equal(dot(w,S.map(j=>h[j])),0);
}
assert.deepEqual(orbits,[[21,["124","125","126","127"]],[21,["124","125","134","135"]],[42,["124","125","136","137"]],[28,["124","125","245","367"]],[84,["124","125","267","345"]],[7,["124","127","147","247"]],[42,["124","127","156","256"]],[21,["124","127","456","567"]],[7,["124","135","236","456"]],[42,["124","135","237","457"]]]);
function binaryHistogram(cols){
  const S=new Set([0]);
  for(const c of cols){
    const a=c.reduce((m,x,i)=>m+x*2**i,0);
    for(const v of [...S])S.add(v^a);
  }
  const hist={};
  for(let a of S){let w=0;while(a){a&=a-1;w++;}hist[w]=(hist[w]??0)+1;}
  return hist;
}
assert.deepEqual(binaryHistogram(flagCols),{0:1,8:21,12:42,14:108,16:56,18:28});
assert.deepEqual(binaryHistogram(petCols),{0:1,4:15,6:32,8:15,12:1});
console.log({minorGcd:hist,orbits,heawoodBinary:binaryHistogram(flagCols),petersenBinary:binaryHistogram(petCols)});
