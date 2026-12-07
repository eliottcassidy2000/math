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

const types=[...forks].sort(),idx=new Map(types.map((x,i)=>[x,i]));
const G=types.map(()=>new Set());
const contexts=new Set();
for(const E of pairs){
  const e=new Set(E.map(key)),common=E.filter(v=>core.has(key(v)));
  const X=base.filter(v=>!e.has(key(v))),Y=E.filter(v=>!core.has(key(v)));
  const box=X.flatMap(x=>Y.map(y=>idx.get(canon([...common,x,y]))));
  const [a,b,c,d]=box;
  for(const [u,v] of [[a,b],[a,c],[b,d],[c,d]]){G[u].add(v);G[v].add(u);}
  contexts.add([...box].sort((i,j)=>i-j).join(","));
}
const root=idx.get(canon(witness.M));
const used=new Set(), components=[];
for(let v=0;v<G.length;v++)if(!used.has(v)){
  const K=new Set([v]);for(const u of K)for(const w of G[u])K.add(w);
  for(const u of K)used.add(u);
  components.push(K.size);
}
function check(a,b){if(JSON.stringify(a)!==JSON.stringify(b))throw Error(JSON.stringify({a,b}));}
check(components.sort((a,b)=>a-b),[3,3,3,10]);
check(G[root].size,6); check(contexts.size,7);
const actual=G.map(S=>[...S].sort((a,b)=>a-b).map(i=>i+1));
check(actual,[[2,5],[1,9],[4],[3,17],[1,9],[9],[9,12],[18],[2,5,6,7,10,11],[9,15],[9],[7],[14],[13,19],[10],[18],[4],[8,16],[14]]);
let w=G.map((_,i)=>BigInt(i===root)),measured=[];
for(let n=0;n<=30;n++){
  if(n%2===0)measured.push(w[root]);
  else check(String(w[root]),'0');
  w=G.map(S=>[...S].reduce((a,i)=>a+w[i],0n));
}
for(let k=3;k<measured.length;k++)check(String(measured[k]),String(9n*measured[k-1]-14n*measured[k-2]+4n*measured[k-3]));
check(measured.slice(0,5).map(Number),[1,6,42,298,2118]);
let ds=[[1,1,1]];
function gcd(a,b){while(b)[a,b]=[b,a%b];return a}
function lcm(a,b){return a*b/gcd(a,b)}
function orbit(m,pell){
  let [a,b]=pell?[32%m,10%m]:[0,1%m],c=a,d=b,t=0;
  do{[a,b]=pell?[(19*a+60*b)%m,(6*a+19*b)%m]:[b,(a+b)%m];t++;}while(a!==c||b!==d);
  return t;
}
for(const [p,e] of [[2,6],[3,4],[5,2],[7,2],[11,1],[13,1],[17,1],[19,1]]){
  const R=Array.from({length:e+1},(_,j)=>[p**j,orbit(p**j,false),orbit(p**j,true)]);
  ds=ds.flatMap(([d,f,g])=>R.map(([x,b,c])=>[d*x,lcm(f,b),lcm(g,c)]));
}
check(ds.length,5040);
check([new Set(ds.map(x=>x[1])).size,new Set(ds.map(x=>x[2])).size,new Set(ds.map(x=>x.slice(1).join(","))).size],[90,52,302]);
check([ds.filter(x=>x[1]===151200),ds.filter(x=>x[2]===37800),ds.filter(x=>x[1]===151200&&x[2]===37800)].map(y=>[y.length,Math.min(...y.map(v=>v[0]))]),[[32,1684800],[112,99225],[16,6350400]]);
console.log("All local graph and clock checks passed.");

const mod=n=>(n%19+19)%19;
function mul([a,b],[c,d]){return [mod(a*c-b*d),mod(a*d+b*c)];}
let xy=[1,0], powers=new Map();
for(let i=1;i<=90;i++){xy=mul(xy,[15,1]);powers.set(i,xy);}
check([18,20,30,45,90].map(i=>powers.get(i)),[[2,15],[17,0],[7,0],[18,0],[1,0]]);
const seq=[1,6,4];
for(let k=3;k<200;k++)seq.push(mod(9*seq[k-1]-14*seq[k-2]+4*seq[k-3]));
check(seq.findIndex((_,i)=>i>0&&i<150&&seq.slice(i,i+3).join()==="1,6,4"),90);
