'use strict';
const assert = require('node:assert/strict');

function F(s,n) {
  if (n === 0) return s === 0 ? 0 : Infinity;
  const q = Math.floor(s/n);
  return n*q*(q-1)+2*q*(s-n*q);
}
let first = Infinity, removed = Infinity;
for (let m=60; m<=1680; ++m) {
  const low = Math.max(m-400, Math.ceil(28*m/57));
  for (let k=low; k<=m; ++k) {
    const demand = 784*m+57*k+27*F(m,56)+F(m-k,1680-m)+F(m,30);
    if (demand > m*(m-1)) continue;
    first = Math.min(first,m);
    removed = Math.min(removed,Math.ceil((28*m+Math.ceil(28*(m-k)/29))/2));
  }
}
assert.equal(first,1665);
assert.equal(removed,23494);

const A=Array.from({length:50},()=>Array(50).fill(0));
const f=(i,j)=>5*i+((j%5+5)%5);
const g=(i,j)=>25+f(i,j);
function edge(x,y){A[x][y]=A[y][x]=1;}
for(let i=0;i<5;i++)for(let j=0;j<5;j++){
  edge(f(i,j),f(i,j+1));
  edge(g(i,j),g(i,j+2));
  for(let k=0;k<5;k++)edge(f(i,j),g(k,j+i*k));
}
for(let i=0;i<50;i++) {
  assert.equal(A[i].reduce((a,b)=>a+b),7);
  for(let j=i+1;j<50;j++)
    assert.equal(A[i][j]+A[i].reduce((a,b,k)=>a+b*A[j][k],0),1);
}
const q=6;
const X=A[0].flatMap((v,i)=>v&&i!==1?[i]:[]);
const Y=A[1].flatMap((v,i)=>v&&i!==0?[i]:[]);
const V=X.flatMap(x=>Y.map(y=>{
  const c=A[x].flatMap((v,i)=>v&&A[y][i]?[i]:[]);
  assert.equal(c.length,1);
  assert.ok(![0,1,...X,...Y].includes(c[0]));
  return c[0];
}));
assert.equal(new Set(V).size,36);
const T=V.map(i=>V.map(j=>A[i][j]));
const ns=T.map((row,i)=>row.flatMap((a,j)=>a||i===j?[j]:[]));
let checked=0, switches={};
function union(rows){return new Set(rows.flat());}
function bin2(v){return v*(v-1)/2;}
function run(P, options) {
  if(options.length){
    options.forEach((x,i)=>run([...P,x],options.filter((_,j)=>i!==j)));
    return;
  }
  const D=P.map((j,i)=>q*i+j), defects=q*q-union(D.map(i=>ns[i])).size;
  for(let v=0;v<q*q;v++){
    const a=D.filter(i=>ns[v].includes(i)), b=D.filter(i=>!a.includes(i));
    const m=a.length,k=b.length,e=+(a.includes(v));
    if(!m) continue;
    const cover=union(a.map(i=>ns[i]));
    const u=b.map(i=>ns[i].filter(j=>!cover.has(j)));
    const collide=u.reduce((s,x)=>s+x.length,0)-union(u).size;
    const ab=a.reduce((s,i)=>s+b.reduce((v,j)=>v+T[i][j],0),0);
    const bb=b.reduce((s,i)=>s+b.reduce((v,j)=>v+T[i][j],0),0)/2;
    assert.equal(defects,k*m+(1+e)*(m-1)+(1-e)*ab+collide);
    assert.ok(collide<=bin2(k)+bb);
    checked++;
    if(k===2&&!e) {
      assert.equal(ab,0);
      assert.equal(collide===2,!!T[b[0]][b[1]]);
      switches[defects]=(switches[defects]??0)+1;
    }
  }
}
run([],Array.from({length:q},(_,i)=>i));
console.log({first,removed,formulaChecks:checked,centerSwaps_HoffmanSingleton:switches});
