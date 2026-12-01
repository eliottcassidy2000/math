"use strict";
// Sparse reference compiler. Supply weights 0/1/2 on moved-orbit pairs,
// and fixed-neighbor labels (-1 for remote). The caller must separately
// enforce the fixed graph, quotient degrees and shell/fixed contact rules.
const mod=x=>(x%3+3)%3;
function makePhaseCompiler(W, fixed) {
  const n=W.length;
  if(fixed.length!==n||W.some(r=>r.length!==n))throw Error("shape");
  const ids=Array.from({length:n},()=>Array(n).fill(null));
  const neighbors=Array.from({length:n},()=>[]);
  const names=[];
  for(let i=0;i<n;i++){
    if(W[i][i]!==0)throw Error("diagonal link");
    let doubles=0;
    for(let j=0;j<n;j++){
      const w=W[i][j];
      if(w!==W[j][i]||![0,1,2].includes(w))throw Error("link weight");
      if(w>0)neighbors[i].push(j);
      if(w===1&&i<j){ids[i][j]=ids[j][i]=names.length;names.push([i,j]);}
      if(w===2)doubles++;
    }
    if(doubles!==+(fixed[i]===-1))throw Error("double matching / fixed-neighbor type");
  }
  // A form is [constant, [variable index, coefficient], ...].
  const single=(i,j)=>[0,[ids[i][j],i<j?1:2]];
  const gains=(i,j)=>W[i][j]===1?[single(i,j)]:[[1],[2]];
  function linear(fs,cs=null) {
    let k=0;const out=new Map();
    for(let i=0;i<fs.length;i++){
      const w=cs?cs[i]:1;k=mod(k+w*fs[i][0]);
      for(const [v,c] of fs[i].slice(1))out.set(v,mod((out.get(v)||0)+w*c));
    }
    return [k,...[...out.entries()].filter(([,v])=>v).sort(([v],[w])=>v-w)];
  }
  function* tests() {
    for(let i=0;i<n;i++)for(let j=i+1;j<n;j++){
      const r=[];let dbl=false;
      if(W[i][j]){r.push(...gains(i,j));dbl=W[i][j]===2;}
      for(const s of neighbors[i])if(W[s][j]){
        if(W[i][s]===2||W[s][j]===2)dbl=true;
        for(const a of gains(i,s))for(const b of gains(s,j))
          r.push(linear([a,b]));
        if(r.length>3)throw Error("route overflow: "+i+","+j);
      }
      const expected=(fixed[i]>=0&&fixed[i]===fixed[j])?0:3;
      if(r.length!==expected)throw Error("route budget: "+i+","+j);
      if(expected===0)continue;
      const eq=linear(r);
      if(eq[0]!==0)throw Error("inhomogeneous equation after double gauge");
      yield {i,j,eq,neq:dbl?null:linear(r.slice(0,2),[1,-1])};
    }
  }
  const val=(f,x)=>mod(f.slice(1).reduce((s,[id,c])=>s+c*x[id],f[0]));
  function accepts(x){
    if(x.length!==names.length||x.some(v=>![0,1,2].includes(v)))throw Error("gain vector");
    for(const {eq,neq} of tests())if(val(eq,x)!==0||(neq&&val(neq,x)===0))return false;
    return true;
  }
  return {names,tests,accepts};
}
const W=[[0,1,1],[1,0,2],[1,2,0]], fixed=[0,-1,-1];
const C=makePhaseCompiler(W,fixed);
for(let a=0;a<3;a++)for(let b=0;b<3;b++)
  if(C.accepts([a,b])!==(a===b))throw Error("Petersen phase compiler");
console.log("Petersen compiler:",JSON.stringify([...C.tests()]));
if(typeof module!=="undefined")module.exports={makePhaseCompiler};

const N=makePhaseCompiler([[0,1,1,1],[1,0,1,1],[1,1,0,1],[1,1,1,0]],[0,1,2,3]);
const tests=[...N.tests()];
if(tests.length!==6||tests.some(x=>x.neq===null))throw Error("K4 weighted budget");
let linear=0,full=0;
for(let w=0;w<3**6;w++){
  const h=Array.from({length:6},(_,i)=>Math.floor(w/3**i)%3);
  if(tests.every(({eq})=>mod(eq[0]+eq.slice(1).reduce((s,[v,c])=>s+h[v]*c,0))===0))linear++;
  if(N.accepts(h))full++;
}
if(linear!==27||full!==0)throw Error("K4 phase obstruction");
console.log("K4: all weighted budgets pass; 27 linear solutions, zero lifts.");
