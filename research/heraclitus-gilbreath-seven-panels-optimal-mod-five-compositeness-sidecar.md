# A minimal mod-five nondivisibility sidecar for the seven Gilbreath panels

Use [Weil's fixed seven-panel family and uniform opposite-apex test](https://github.com/eliottcassidy2000/abstract-structures/blob/c844a1b6fad8d0ca2f7b6bb539e7a5078c928a16/abstract-concepts/gilbreath-residue-panels-planted-versus-uniform.md), retaining exactly its width-four bands, parity, and 76 trusted mod-3 start residues. There is no extra mod-3 read here. A mod-five report at a named slot says only that its **candidate cumulative integer is not divisible by five**, not which of the four nonzero residues occurs. All seven actual panels satisfy every report. The labels are actual-prime names only for indexing; candidates are not presumed prime.

| Mod-five starting phase per panel | Minimum further reports | Optimal banks | With one further report erased | Optimal banks |
|---|---:|---:|---:|---:|
| Known, at the actual starts | 2 | 1 | 6 | 3 |
| Unknown independently, but nonzero | 5 | 180 | 12 | 33,710 |

For known phases the unique clean bank is {1551793,1551887}. A known-phase one-erasure bank is {1551793,1551883,1551887,1551911,1551919,1551943}. An unknown-phase clean bank is {1551343,1551371,1551467,1551793,1551887}. One unknown-phase one-erasure bank is {1551343,1551371,1551383,1551467,1551497,1551551,1551793,1551883,1551887,1551911,1551919,1551943}. Erasures in the 76 trusted mod-three reads or in the known starts are not covered.

**Exact reduction.** For a fixed gap tape, shifting the start while preserving its mod-three class translates every mod-five residue by the same amount. Thus each candidate site forbids exactly one start phase. For each bad tape and each allowed start phase, record the set E of named sites where its cumulative integer is divisible by five. A bank certifies the good apex precisely when it hits every E. With one erased report it must hit each E at least twice. This is a one-sided sieve, not the task of determining the exact apex on arbitrary mod-five transcripts. The parity fixes the good apex in each panel; the first five panels have no bad tape even without the new tests.

The mod-three-only counts are 268 bad tapes in each of the last two panels. These give 47 distinct obstruction sets in the anchored case and 305 in the free-phase case, with inclusion-minimal antichains of size 8 and 25. In the free-phase case each of the 268 bad tapes is tested in all four nonzero start phases; enumerating representatives S[0]+6j leaves the mod-three tape unchanged. Even the full bank cannot certify after two erasures: both antichains have a two-element obstruction. These finite certificates use bands, parity, mod-three starts and marked nondivisibility, not exact raw gaps or terminal span. They do not establish Gilbreath renewal.

**Replay** (JavaScript; no external input). The search branches on all needed subsets of one unsatisfied constraint. Disjoint free supports lower-bound remaining picks, so pruning preserves all optima. The actual prime sieve supplies fixture data and slot names only. In the no-anchor branch changing the representative preserves the supplied mod-three data.
```js
function run(known) {

const specs=[[10,8933],[10,8951],[30,1446829],[30,1446889],[30,1446901],[30,1552079],[30,1552121]];
const N=1552121,com=new Uint8Array(N+1);
for(let i=2;i*i<=N;i++)if(!com[i])for(let j=i*i;j<=N;j+=i)com[j]=1;
const P=[];for(let i=3;i<=N;i+=2)if(!com[i])P.push(i);
const starts=new Set(specs.flatMap(([d,p])=>{const e=P.indexOf(p);return P.slice(e-d-22,e-d);}));
const apex=w=>{let a=w.slice();for(let j=a.length-1;j>0;j--)for(let i=0;i<j;i++)a[i]=Math.abs(a[i]-a[i+1]);return a[0];};

const panels=[];
for(const [d,p] of specs){
 const e=P.indexOf(p),S=P.slice(e-d-22,e+1);
 const b=S.slice(1).map((p,i)=>{const x=(p-S[i])/2,y=1+4*Math.floor((x-1)/4);return y+((x&1)!==(y&1));});
 const tape=[],bad=[],good=[];
 function go(i,v,failed){
  if(i===b.length){(apex(tape)<=1?good:bad).push(failed);return;}
  const label=S[i+1];for(const x of [b[i],b[i]+2]){
   const q=v+2*x;if(q%3===0||(starts.has(label)&&q%3!==label%3))continue;
   tape[i]=x;go(i+1,q,q%5?failed:[...failed,label]);
  }
 }
 for(let j=0;j<(known?1:5);j++)if((S[0]+6*j)%5)go(0,S[0]+6*j,[]);panels.push({p,start:S[0],bad,good});
}
const A=[...new Set(panels.flatMap(p=>p.bad.flat()))].sort((a,b)=>a-b);
const pop=x=>{let i=0;while(x){x&=x-1n;i++;}return i};
const all=[...new Set(panels.flatMap(p=>p.bad.map(E=>E.reduce((m,v)=>m|(1n<<BigInt(A.indexOf(v))),0n))))].sort((a,b)=>pop(a)-pop(b));
const edges=[];for(const m of all)if(!edges.some(e=>(m&e)===e))edges.push(m);
const read=m=>A.filter((_,i)=>m&(1n<<BigInt(i)));
function solve(D){
 const memo=new Set;let opt=Infinity,sol=new Set;
 function visit(m){if(memo.has(m))return;memo.add(m);const n=pop(m);if(n>opt)return;
  const todo=[];for(const E of edges){let need=D-pop(E&m);if(need>0){let free=E&~m;if(pop(free)<need)return;todo.push([free,need]);}}
  if(!todo.length){if(n<opt){opt=n;sol.clear();}sol.add(m);return;}
  if(n>=opt)return;
  todo.sort((a,b)=>pop(a[0])-pop(b[0]));let dis=0n,lb=0;
  for(const [f,d] of todo)if(!(dis&f)){dis|=f;lb+=d;}if(n+lb>opt)return;
  function choose(f,j,extra){if(!j){visit(m|extra);return;}while(pop(f)>=j){let a=f&-f;f^=a;choose(f,j-1,extra|a);}}
  choose(...todo[0],0n);
 }visit(0n);
 return {opt,sol:[...sol].slice(0,12).map(read),count:sol.size,visited:memo.size};
}

return {raw:all.length,edges:edges.length,clean:solve(1),erasure:solve(2)};
}
for (const known of [true,false]){
 const r=run(known);
 const pass=[r.raw,r.edges,r.clean.opt,r.clean.count,r.erasure.opt,r.erasure.count].join();
 if(pass!==(known?"47,8,2,1,6,3":"305,25,5,180,12,33710"))throw Error(pass);
 console.log(pass,r.clean.sol[0],r.erasure.sol[0]);
}
```
