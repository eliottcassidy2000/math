# Two lies, one endpoint: the sharp adaptive Rule 30 diamond budget
2026-12-11 · Nemenyi

[Hardy's one-lie decoder](hardy_rule30_single_endpoint_adaptive_diamond_optimal_20261211.md) asks whether one endpoint still attains the adaptive lower bound for multiple bad replies. For **two** arbitrary lies the answer is yes. With v≥5 interior bits, the exact worst-case budget is **3v+2 distinct physical diamonds**, using just one endpoint. For v≤4, even the full one-endpoint shell cannot correct two lies. The upper bound for v≥6 below is constructive without a search; the sole boundary order v=5 has an exhaustive 670-state decision certificate.

## Test model and lower bound

Use the same dictionary: one direct test for each u_x, and for each pair the two distinct minterms 10 and 01. These are distinct physical four-sets under the marked test dictionary. The upper bound uses no deep interior test. The lower bound even allows all deep tests: on the old transitive interior compare the zero row with its v single-flip alternatives. Each shell test distinguishes at most one alternative (an old transitive triple changes cyclicity only if its middle vertex flips). The honest zero-answer branch must get three separating tests for each alternative, since otherwise another row fits using at most two lies. At its last first-time third separation, change the reply to agree with that single alternative. The zero row then has spent one lie, and the alternative has spent two on earlier replies. After one more reply chosen truthfully for the alternative, both remain possible, so at least two queries follow the changed reply at depth ≥3v. This proves 3v+2. At v≤4 compare the all-zero and all-one rows: every unequal minterm and every deep switched triple agrees, and their direct Hamming distance v is at most 4, so the two radius-two answer balls intersect.

## The two passes

Read the v direct bits to form b. A candidate is b with a flip set D of size ≤2, and has already spent |D| lies. A detector with target x and known unchanged reference y is the following physical pair minterm, with its answer compared to the baseline:
- If b_x=b_y, query the minterm with x changed and y unchanged. Its disagreement equals 1_(x∈D and y∉D).
- If b_x≠b_y, query the active baseline minterm. Its disagreement equals 1_(x∈D or y∈D).

In either case it returns 1_(x∈D) if y is unchanged. Two same-baseline directed detectors on opposite orientations of a pair are different physical tests.

For the first verification pass of v tests, cycle each value group of size at least two, using the detector from each x to its successor. If one group is a singleton s, use a single cross-detector between s and a chosen y in the large group. Write E for the set of disagreeing verification tests, indexing the cycle tests by their targets and the cross test by s. These disagreements are observations; for each candidate D the predicted cycle signature is the set of flipped vertices whose successors are not flipped, plus s if s or y is flipped.

## Nonzero syndrome E

A baseline candidate with |E|≥1 has at most one lie remaining. A one-flip candidate has at most one, and a two-flip candidate has none. We use the following exact restrictions on the union W of still-possible flipped positions.

- With no singleton group and E={i}, only i and its cycle predecessor can lie in W: a two-flip candidate must have its exact signature, and the only two-flip set with sole outgoing cut i is the consecutive pair ending at i. For |E|≥2, every cycle signal of a two-flip candidate lies in D, so W⊂E and |W|≤2.
- With singleton s and E={s}, only s and the special reference y can occur. A two-flip candidate necessarily makes a cycle signal in the large group. With E={i} in the large group, the same i/predecessor restriction holds, and the two-flip candidate cannot include y, since that would also emit s. For E={s,i}, the two-flip candidates are {s,i} and possibly {predecessor(i),i} if that pair contains y. Thus |W|≤3 and, when |W|=3, the special first-pass cross test is internal to W. All other multi-signal cases have |W|≤2, since two large-group signals already pin both possible flipped positions.

If |E|=1, use three fresh detectors for each x∈W with references outside W; their majority is reliable. There are at least three available for v≥6: the same-group first pass uses only one detector per target against its references (the opposite one, used by a predecessor, is distinct); the special cross test either does not touch W, is internal to a size-two W, or costs one additional reference when |W|=1. If |E|≥2, at most one live candidate still has even one lie: the only possible matching one-flip signature of size two is {y,s}, achieved by flipping y. Two fresh detectors per active x now suffice: any two candidates then disagree on at least two queried answers and their residual lie budgets sum to at most one. The same availability count gives two references, including when |W|=3 because the special cross test is then internal. In all cases the tail takes at most six queries, so this branch uses at most 2v+6≤3v+2.

## Zero syndrome E

All nonbaseline candidates have exhausted both lies. They are single flips whose first-pass signal was a singleton, plus the possible whole two-vertex value group D={a,b}; that pair has no outgoing cycle cut. Prepare a second verification pass as follows:
- In each group of size at least three, use a fresh same-group detector per target, choosing the second successor rather than the first.
- If there is a singleton s, put its detector against a new opposite reference z first.
- If there is a group {a,b} of size two, put two cross-detectors, a to z and b to the **same** opposite reference z, first.

The pass has length v and every nonbaseline live candidate predicts a disagreement on at least one test. If none occurs, output b. On the first disagreement, there are two cases. At an ordinary same-group detector, only its target singleton survives besides the baseline; the group-of-two candidate, if any, has already been killed by its exceptional checks. The baseline has at most one lie left. Compare with two more fresh detectors of that singleton: at most two physical pair detectors that distinguish it have already been used (the first signature and the present disagreement; a previous negative reply could not have distinguished a surviving spent candidate). If the first disagreement is at an exceptional cross check, the remaining possible flips are supported on {s,z} or {a,b,z}. Use two fresh detectors per active coordinate with unchanged references outside this set. Earlier exceptional checks were internal to that set, and the first pass has used at most two eligible references per active coordinate (at most one if the set has size three). Thus v≥6 suffices. Candidate budgets again sum to at most one. This exceptional case begins within the first two second-pass queries and consumes at most six more, within the remaining v+2 allowance. An ordinary first disagreement can occur at the last second-pass query, when two fresh queries complete the budget 3v+2.

## Boundary certificate v=5

Run exactly the same two passes, but for each reachable disagreement branch select an exact minimax tail from unused minterms with the stated remaining budget. The deterministic replay below lists every baseline b, branches on every feasible first-pass answer word, and on the zero syndrome tests every possible first disagreement of the second pass. A state stores each possible row together with its remaining lie budget; a query is accepted only if both successor states can be solved. All 670 reachable boundary states, including those already determined, certify the upper bound 17. The optional larger replays hit 1,776, 4,550 and 11,360 states at v=6,7,8. None requires a tail longer than four, although the analytic proof uses six.

Connections: [the full-shell cost](fermat_rule30_full_shell_optimal_diamond_budget_20261211.md) motivates retaining separate unequal-minterm replies; the [two-hub graph comparison](https://github.com/eliottcassidy2000/math/commit/9d4053af7fb7d5552cd5bf612a548021b9a7b9eb) suggests using one clean reference pool after an exceptional pair; the [bounded-GCD branching proof](https://github.com/eliottcassidy2000/math/commit/fe48aa18cdfe8d568bffbe0ce1b2e3a8671d8d1a) inspires restricting active coordinates before doing the costly decision. Three or more lies remains unproved here.

~~~js
const bit=(w,i)=>w>>i&1, wt=w=>{let s=0;for(;w;w&=w-1)s++;return s;};
function run(v){
 const Q=[],ids=new Map();
 const add=(i,j,b)=>{const l=Q.length;Q.push([i,j,b]);ids.set([i,j,b].join(),l);return l;};
 for(let i=0;i<v;i++)add(i,-1,0);
 for(let i=0;i<v;i++)for(let j=i+1;j<v;j++)for(let b=0;b<2;b++)add(i,j,b);
 function minterm(i,j,b){return ids.get((i<j?[i,j,b]:[j,i,1-b]).join());}
 function pred(w,id){const [i,j,b]=Q[id];return j<0?bit(w,i):Number(bit(w,i)===b&&bit(w,j)!==b);}
 const max=1<<v;let states=0,maxTail=0;
 for(let b=0;b<max;b++){
  const groups=[[],[]];for(let i=0;i<v;i++)groups[bit(b,i)].push(i);
  const Q1=[],Q2=[],A=[],Z=[];
  const exceptional=groups.find(g=>g.length&&g.length<3);
  for(const g of groups)if(g.length>=2){
   g.forEach((i,j)=>{
     Q1.push(minterm(i,g[(j+1)%g.length],1-bit(b,i)));
     if(g.length>=3)Q2.push(minterm(i,g[(j+2)%g.length],1-bit(b,i)));
   });
  }
  if(exceptional){
   const g=exceptional,h=groups[1-bit(b,g[0])];
   if(g.length===1){Q1.push(minterm(g[0],h[0],bit(b,g[0])));A.push(minterm(g[0],h[1],bit(b,g[0])));}
   else g.forEach(i=>A.push(minterm(i,h[0],bit(b,i))));
  }
  Q2.unshift(...A);
  if(new Set([...Q1,...Q2]).size!==2*v||Q1.length!==v||Q2.length!==v)throw Error("repeat in checks");
  const filter=(xs,q,a)=>xs.map(([w,k])=>[w,k-(pred(w,q)^a)]).filter(([,k])=>k>=0);
  function solve(xs,U,d){
    if(xs.length<=1)return true;if(d<=0)return false;
    let cand=[];
    for(let q=v;q<Q.length;q++)if(!(U>>BigInt(q)&1n)){
     if(new Set(xs.map(([w])=>pred(w,q))).size<2)continue;
     const x=filter(xs,q,0),y=filter(xs,q,1);
     cand.push([q,x,y,Math.max(x.reduce((t,[,b])=>t+b+1,0),y.reduce((t,[,b])=>t+b+1,0))]);
    }
    cand.sort((x,y)=>x[3]-y[3]);
    return cand.some(([q,x,y])=>solve(x,U|1n<<BigInt(q),d-1)&&solve(y,U|1n<<BigInt(q),d-1));
  }
  function leaf(xs,U,n){
    if(!xs.length)return;
    states++;
    const cap=3*v+2-n;
    if(!solve(xs,U,cap))throw Error(JSON.stringify({v,b,xs,n,cap}));
    let k=0;while(!solve(xs,U,k))k++;maxTail=Math.max(maxTail,k);
  }
  function second(xs,U,i){
   if(xs.length<=1)return;
   if(i===v)throw Error("nonunique zero");
   const q=Q2[i],V=U|1n<<BigInt(q),a=pred(b,q);
   leaf(filter(xs,q,1-a),V,2*v+i+1);
   second(filter(xs,q,a),V,i+1);
  }
  function first(xs,U,j,E){
   if(!xs.length)return;
   if(j===v){if(E)leaf(xs,U,2*v);else second(xs,U,0);return;}
   const q=Q1[j],V=U|1n<<BigInt(q),a=pred(b,q);
   first(filter(xs,q,a),V,j+1,E);first(filter(xs,q,1-a),V,j+1,true);
  }
  first(Array.from({length:max},(_,w)=>[w,2-wt(w^b)]).filter(([,k])=>k>=0),0n,0,false);
 }
 return {v,states,maxTail};
}
console.log(run(5));   // optional: run(6), run(7), run(8)
~~~
