'use strict';

const assert = require("node:assert/strict");
function pop(x) {
  let n = 0;
  for (; x; x &= x - 1) n++;
  return n;
}
function xorOf(xs) { return xs.reduce((x,y)=>x^y,0); }

// Rank-four check. The matrix columns are low bits u and high bit b[u].
const n = 7, radix = 6, size = radix ** n;
const powers = Array.from({length:n},(_,i)=>radix**i);
const all = powers.reduce((a,b)=>a+b,0);
const linearWords = Array.from({length:8}, (_,a) =>
  Array.from({length:n},(_,i)=>(pop(a & (i+1)) & 1)<<i).reduce((x,y)=>x|y,0));
const covered = new Set(), hist = [0,0,0,0];
let patterns = 0, vectors = 0;
for (let b=0;b<128;b++) {
  if (covered.has(b)) continue;
  patterns++;
  for (const h of linearWords) covered.add(b^h);
  const columns = powers.map((_,i)=>(i+1)+8*((b>>i)&1));
  const rows = linearWords.map(h=>h^b);
  const packets = [];
  for (let J=1;J<128;J++) {
    if (xorOf(columns.filter((_,i)=>J>>i&1))!==8) continue;
    if (packets.some(([K])=>(J&K)===K)) continue;
    packets.push([J,powers.reduce((x,p,i)=>x+p*(J>>i&1),0)]);
  }
  const tab = new Uint8Array(size), caps = new Uint8Array(n);
  for (let id=0;id<size;id++) {
    vectors++;
    let q=id, supp=0;
    for (let i=0;i<n;i++) { caps[i]=q%radix; q=(q-caps[i])/radix; if(caps[i])supp|=1<<i; }
    for (const [J,shift] of packets) if ((J&supp)===J)
      tab[id]=Math.max(tab[id],1+tab[id-shift]);
    let minOdd=5;
    for (const word of rows) {
      let wt=0;
      for (let i=0;i<n;i++) if (word>>i&1) wt+=caps[i];
      minOdd=Math.min(minOdd,wt);
    }
    for (let L=0;L<4;L++) {
      if (L+minOdd<5 || L+tab[id]>=4) continue;
      hist[L]++;
      assert.equal(supp,127);
      assert.equal(packets.length,7);
      assert(packets.every(([J])=>pop(J)===3));
      for (let i=0;i<7;i++) assert.equal(packets.filter(([J])=>J>>i&1).length,3);
      assert(7+3*(L+tab[id-all])>=12);
    }
  }
}
assert.equal(patterns,16);
assert.equal(vectors,4478976);
assert.deepEqual(hist,[28,7,1,0]);

// Exhibit the separation in rank four, build physical Cayley generators,
// and cross-check sets of character failures via the two descriptions.
const H = [8,8,9,10,11,12,13,14,15];
const syndrome = J => xorOf(H.filter((_,i)=>J>>i&1));
const F = new Set(Array.from({length:512},(_,i)=>i).filter(i=>syndrome(i)===0));
assert.equal(F.size,32);
const basis=[], span=new Set([0]);
for (const row of F) if (!span.has(row)) {
  basis.push(row);
  for (const old of [...span]) span.add(old^row);
}
const S=H.map((_,i)=>basis.reduce((a,r,j)=>a+((r>>i&1)<<j),0));
assert.equal(new Set(S).size,9); assert(!S.includes(0));
for (const a of S) for (const b of S) assert(!S.includes(a^b));
const pkts=Array.from({length:512},(_,i)=>i).filter(i=>syndrome(i)===8);
assert.equal(pkts.length,32);
assert(pkts.every(J=>3*pop(J&3)+pop(J>>2)>=3));
assert.equal(Math.min(...pkts.map(pop)),1);
for(let x=0;x<32;x++){
  const C=S.reduce((a,y,i)=>a+(((pop(x&y)&1)^1)<<i),0);
  assert(pkts.includes(C));
}
const lines=pkts.filter(J=>(J&3)===0&&pop(J)===3);
assert.equal(lines.length,7);
for (const i of lines) for (const j of lines) assert(i&j);
for(let i=2;i<9;i++) assert.equal(lines.filter(J=>J>>i&1).length,3);

// Square-sum inverse-colors, independent of the rank-four enumeration.
function squareEdges(n) {
  const E=[];
  for(let i=1;i<=n;i++) for(let j=i+1;j<=n;j++){
    const k=Math.sqrt(i+j);
    if(Number.isInteger(k))E.push([i,j,1<<(k-2)]);
  }
  return E;
}
function cycleSpace(n,edges) {
  const adj=Array.from({length:n+1},()=>[]);
  for(const [i,j,d] of edges){adj[i].push([j,d]);adj[j].push([i,d]);}
  const label=Array(n+1).fill(-1), R=new Set([0]);
  for(let v=1;v<=n;v++)if(label[v]<0){
    label[v]=0;
    const stack=[v];
    while(stack.length){
      const i=stack.pop();
      for(const [j,d] of adj[i])if(label[j]<0){
        label[j]=label[i]^d;stack.push(j);
      }else for(const r of [...R])R.add(r^label[i]^label[j]^d);
    }
  }
  return R;
}
assert.deepEqual([...cycleSpace(14,squareEdges(14))],[0]);
const E15=squareEdges(15);
const raw15=cycleSpace(15,E15);
assert.equal(raw15.size,2);
assert.equal(pop([...raw15][1]),3);
const split15=cycleSpace(15,E15.map(([i,j,x])=>[i,j,i===1&&j===15?64:x]));
assert.equal(split15.size,2);
assert.equal(pop([...split15][1]),5);
const E29=squareEdges(29);
const R29=cycleSpace(29,E29);
assert.equal(R29.size,32); assert([...R29].some(r=>pop(r)===1));
const c=[0,2,1,2,1,2,3,1,2,3,2,3,2,1,4,1,0,2,1,0,3,0,1,4,3,2,1,2,4];
assert(E29.every(([i,j])=>[1,4].includes((c[i-1]-c[j-1]+5)%5)));
for(const [i,j] of [[6,19],[6,30],[19,30]])assert(squareEdges(30).some(([a,b])=>a===i&&b===j));

console.log({patterns,vectors,fractionalRepairHistogram:hist,exhibitGenerators:S,
  exhibitEdges:144,exhibitUncut:16,optimalFailure:"3/13",squareSumFirstRecoloring:15,
  squareSumC5Through:29});
