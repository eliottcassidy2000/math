# Exactly 25 mod-three screens in the first-217-cut Gilbreath model

2026-12-19. The [zero-exact-source-read certificate](https://github.com/eliottcassidy2000/math/blob/d55c491c823f05ed25d8211ba57b276400384519/research/heraclitus-gilbreath-zero-exact-reads-mod-three-phase.md) used 29 specified mod-3 conditions. The [witness packing](https://github.com/eliottcassidy2000/math/blob/c863aee6df4289325d350cf446d78c151f4e72ec/research/heraclitus-gilbreath-mod-three-first-217-screen-packing.md) gave a lower bound of 14. The exact minimum is **25** in the following restricted model: certify the wall values through depth 64 by cut 217, with positive half-gaps bounded by 36, the measured mod-8 color triangle through depth 64, starting mark 3, and with only a selectable mod-3 nondivisibility check at each of the first 217 cumulative marks. This does not price other kinds of observation, certificates using later cuts, or the inference of the supplied colors from primes.

One optimal bank, with cuts indexed by the number of half-gaps already appended, is:
```
25, 30, 31, 38, 39, 44, 60, 76, 88, 96, 97, 99, 106, 148, 151, 152, 156, 170, 184, 185, 191, 194, 202, 216, 217
```

## Exact subset dynamic program

Construct the layered right-boundary graph, with the current mod-3 phase and an early-wall failure flag included in each state. Mark edges whose new phase is zero. A screen at a cut removes all marked edges entering that layer. Truncate diagonal data after depth 64, the highest supplied color: future appends through this depth are functions of the stored diagonal, and the failure flag preserves all earlier wall claims.

At cut 217, take the flagged states as the bad terminals. Propagate backwards along the unrestricted graph to discard any state that cannot reach a bad terminal. Those discarded states cannot become dangerous when edges are removed. The surviving graph is small: at most 45 states in any layer, with 12 bad terminals.

Then scan forward. A dynamic state is the *entire subset* of still reachable dangerous states. At each cut choose whether to forbid phase zero. Intersecting with surviving edges and taking the union of successors gives a deterministic subset transition. Add one to the cost for choosing a screen. If two screen histories reach the same subset at the same cut, retain the smaller cost: their future options are exactly identical. The unique objective is the minimum cost of reaching the empty subset at cut 217. The code uses integer mask keys, enumerates both transitions from every live subset, and never invokes a numerical optimizer. There are 827,461 subset states counted across the 217 noninitial layers, at most 60,485 in a layer. The exact empty-subset cost is 25. I independently ran the new bank through the original unobstructed-color boundary verifier; no flagged history survived.

The all-panel binary reset for the zero-exact-read proof remains a separate check: measured colors alone bounded every row-64 value by one; the screens are used to exclude early-wall failures. Neither part claims those measured colors are a consequence of congruences.

## How many banks attain the optimum?

Exactly **3,684,143,232** distinct 25-cut banks attain the optimum. Every optimum contains cuts **30, 31, 38, 39, 44, 99, 217**, and 106 cuts occur in at least one optimum. To count without duplication, annotate each optimal-cost subset by the number of histories reaching it. On a cost tie add their counts, union their possible cuts and intersect their mandatory cuts. Every fixed screen bank has exactly one path through this deterministic subset graph, so the annotating counts enumerate banks, not internal nondeterministic fold histories. The seven cuts are mandatory among minimum-size banks, not necessarily among larger sufficient banks.

## Standalone exact replay

```js
function exactScreens(K=217,D=64){
 const p=[],sv=new Uint8Array(2000);for(let i=2;p.length<K+2;i++)if(!sv[i]){p.push(i);for(let j=i*i;j<sv.length;j+=i)sv[j]=1;}
 const data=p.slice(2).map((v,i)=>(v-p[i+1])/2);
 let states=[{d:[],f:0,bad:false}],truth=[];
 const stages=[],sizes=[states.length];
 for(let n=1;n<=K;n++){
  const next=[data[n-1]];
  for(let j=0;j<Math.min(truth.length,D);j++)next.push(Math.abs(next[j]-truth[j]));
  truth=next;const cs=next.map(v=>v&7),New=[],dict=new Map(),arcs=[];
  for(const [i,st] of states.entries())for(let u=cs[0]||8;u<=36;u+=8){
   const d=[u];let ok=true;
   for(let j=1;j<cs.length;j++){const v=Math.abs(d[j-1]-st.d[j-1]);if((v&7)!==cs[j]){ok=false;break;}d.push(v);}
   if(!ok)continue;
   const f=(st.f+2*u)%3,bad=st.bad||(n<=D+1&&d.at(-1)>1), key=String.fromCharCode(...d,40+f+3*Number(bad));
   let id=dict.get(key);
   if(id===undefined){id=New.length;dict.set(key,id);New.push({d,f,bad});}
   arcs.push([i,id,f===0]);
  }
  stages.push(arcs);states=New;sizes.push(states.length);
 }
 let good=states.flatMap((s,i)=>s.bad?[i]:[]),terminal=good.length;
 const back=[], widths=[good.length];
 for(let n=K-1;n>=0;n--){
  const targets=new Map(good.map((v,k)=>[v,k])), sources=[...new Set(stages[n].filter(([,v])=>targets.has(v)).map(([u])=>u))];
  const index=new Map(sources.map((v,k)=>[v,k]));
  const all=new Array(sources.length).fill(0n), keep=all.slice();
  for(const [u,v,hit] of stages[n])if(targets.has(v)){
   const bit=1n<<BigInt(targets.get(v)),i=index.get(u);
   all[i]|=bit;if(!hit)keep[i]|=bit;
  }
  back.push([all,keep]);good=sources;widths.push(good.length);
 }
 if(good.length!==1||good[0]!==0)throw Error("initial reachability");
 const small=back.reverse(),stats=[];let dp=new Map([[1n,{cost:0,bank:[],count:1n,or:0n,and:0n}]]);
 for(let n=0;n<K;n++){
  const [a,b]=small[n], out=new Map(), bits=a.map((_,k)=>1n<<BigInt(k));
  function put(k,v){const cur=out.get(k);if(!cur||v.cost<cur.cost)out.set(k,v);else if(v.cost===cur.cost)out.set(k,{...cur,count:cur.count+v.count,or:cur.or|v.or,and:cur.and&v.and});}
  for(const [mask,r] of dp){
   let A=0n,B=0n;
   for(let k=0;k<bits.length;k++)if(mask&bits[k]){A|=a[k];B|=b[k];}
   put(A,r);const bit=1n<<BigInt(n);
   put(B,{cost:r.cost+1,bank:[...r.bank,n+1],count:r.count,or:r.or|bit,and:r.and|bit});
  }
  dp=out;stats.push(out.size);
  if(dp.size>1000000)throw Error("state count too large "+[n+1,dp.size]);
 }
 const r=dp.get(0n);
 return {r,peak:Math.max(...stats),total:stats.reduce((s,t)=>s+t,0),width:Math.max(...widths),written:sizes.reduce((s,t)=>s+t,0),terminal};
}
const v=exactScreens();
if(v.r.cost!==25||v.peak!==60485||v.total!==827461||v.width!==45||v.terminal!==12||
   v.r.bank.join()!=="25,30,31,38,39,44,60,76,88,96,97,99,106,148,151,152,156,170,184,185,191,194,202,216,217")throw Error("integer subset certificate");
const cutlist=m=>Array.from({length:217},(_,i)=>i+1).filter(k=>(m>>BigInt(k-1))&1n);
if(String(v.r.count)!=="3684143232"||cutlist(v.r.and).join()!=="30,31,38,39,44,99,217"||cutlist(v.r.or).length!==106)throw Error("optimal-bank census");
```
