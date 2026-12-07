const base=[[0,0],[1,0],[2,0],[3,0],[3,1],[4,1]];
const actions=[];
for(const swap of [false,true])for(const i of [-1,1])for(const j of [-1,1])
  actions.push(([x,y])=>swap?[i*y,j*x]:[i*x,j*y]);
const shapes=actions.map(f=>base.map(f));
const key=([x,y])=>x+","+y;
const raw=P=>P.map(key).sort().join(";");
const unpack=k=>k.split(";").map(x=>x.split(",").map(Number));
const canon=P=>actions.map(f=>{
  let Q=P.map(f);
  const a=Math.min(...Q.map(v=>v[0])),b=Math.min(...Q.map(v=>v[1]));
  return raw(Q.map(([x,y])=>[x-a,y-b]));
}).sort()[0];
function copiesTouching(P){
  const placements=new Map();
  for(const o of shapes)for(const [x,y] of P)for(const [u,v] of o){
    const E=o.map(([a,b])=>[a+x-u,b+y-v]);
    placements.set(raw(E),E);
  }
  return [...placements.values()];
}
const core=new Set(base.map(key));
const forks=new Set(),pairs=[];
let max=0;
for(const E of copiesTouching(base)){
  if(raw(E)===raw(base))continue;
  const e=new Set(E.map(key)), common=E.filter(v=>core.has(key(v)));
  max=Math.max(max,common.length);
  if(common.length!==4)continue;
  pairs.push(E);
  for(const x of base.filter(v=>!e.has(key(v))))
    for(const y of E.filter(v=>!core.has(key(v))))
      forks.add(canon([...common,x,y]));
}
const hist={};let witness;
for(const k of forks){
  const M=unpack(k),marked=new Set(M.map(key)),holes=new Set();
  for(const E of copiesTouching(M)){
    const gap=E.filter(v=>!marked.has(key(v)));
    if(gap.length===0)throw Error("terminal board");
    if(gap.length===1)holes.add(key(gap[0]));
  }
  if(holes.size<2)throw Error("not a fork");
  hist[holes.size]=(hist[holes.size]??0)+1;
  if(!witness||holes.size>witness.holes.length)witness={M,holes:[...holes]};
}
const ans={max,pairs:pairs.length,types:forks.size,hist,witness};

if(max!==4||pairs.length!==8||forks.size!==19||JSON.stringify(hist)!==JSON.stringify({"2":18,"4":1}))
  throw Error(JSON.stringify(ans));
// Ordered words of length <=5 over E,N, detected on their own chain.
function entry(word, chain){
  let at=0;
  for(const c of word){if(chain[at]!==c)return 0;at++;}
  return +(at===chain.length);
}
let words=[""];
for(let j=1;j<=5;j++)words.push(...Array.from({length:1<<j},(_,i)=>Array.from({length:j},(_,k)=>i>>k&1?"E":"N").join("")));
for(const w of words)for(const v of words)if(entry(w,v)!==+(w===v))throw Error("word");
console.log(ans);
