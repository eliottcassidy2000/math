# Exact phase-gate query budgets once the Lonely Runner census class is known

The [full scaled-core census](riemann_lrc_scaled_core_no_cross_scale_collisions_20261210.md) has nine ambiguity classes (thirty pairs). Here the question is to recover the actual good-time set **after its ordinary census is known**, not to choose a universal bank before knowing that census. A reading is still an integer count on a rational q-grid after imposing the closed extra gate \(\|t-\phi\|\ge1/14\).

The exact worst-case budgets are below. The number is optimal even for an adaptive method that chooses the phase and denominator after each answer. Moreover **the same number suffices without adaptivity**, using the listed common denominator and phases. That denominator is the smallest common denominator that attains the optimal depth for its row.

| Core D | Possible extra speeds | Readings | q | Phases |
|---:|---|---:|---:|---|
| 4 | 13, 39 | 1 | 56 | 2/7 |
| 5 | 13, 26, 39, 52 | 2 | 70 | 1/7, 3/14 |
| 6 | 13, 65 | 1 | 28 | 2/21 |
| 7 | 13, 26, 39, 52, 65, 78 | 3 | 98 | 0, 6/49, 13/49 |
| 8 | 13, 39, 65 | 1 | 112 | 3/112 |
| 9 | 13, 65 | 1 | 42 | 13/63 |
| 9 | 26, 52 | 1 | 42 | 2/7 |
| 10 | 13, 39 | 1 | 28 | 19/140 |
| 11 | 13, 39 | 1 | 154 | 23/154 |

In particular D=8 admits a single **three-valued** reading. D=7 is different: even an adaptive decision tree needs three readings *within that one six-element class*. The information counts are not just pair-separation lower bounds. The separate [fixed universal three-gate bank](riemann_lrc_three_optimal_shared_phase_gates_20261210.md) remains useful if the phases have to be fixed before the census is known.

## Finite reduction and exact optimality check

The positive intervals agree within each class; so do all isolated positions common to every candidate. At each proposed query the differing isolated positions give the integer offsets relative to the first candidate's count; the count of that candidate is fixed and computable from the class and query. Subtracting it loses no information even for a branching strategy.

There are two finite reductions for a single query. First, if the set of relevant reduced denominators dividing q is B, replacing q by lcm(B) gives exactly the same set of relevant divisors, since lcm(B) divides q. This can change the common offset but not the partition of candidates. Thus it is sufficient to test the least common multiples of all subsets of the finitely many relevant denominators, even if the strategy changes denominators. Second, all gates are constant on each component between the phases at distance 1/14 from one of the differing isolated points. Test one midpoint in each component and test every boundary separately, since the gate is closed. The replay uses integer cross multiplication throughout.

Each tested query partitions the candidate set by integer offset. For a subset S of candidates the minimum worst-case depth satisfies
\[
b(S)=1+\min_{\text{nonconstant partitions}}\max_{C} b(S\cap C),
\]
with depth zero on singletons; C ranges only over cells meeting S. The recurrence enumerates all first queries and then all possible conditional subproblems. For D=7, every first query leaves at least one cell that no single subsequent query separates; the recurrence finds depth three. For common-denominator optimality rerun the same recurrence with each denominator in ascending order, holding it fixed for the entire tree. For nonadaptive sufficiency additionally check a fixed bank against every pair; the listed banks attain the adaptive lower bound.

## Reproducible arithmetic

The first section replays the core and the symmetric differences. The second independently enumerates all gate partitions, searches optimal decision trees and fixed banks, and checks the displayed table. Reflection accounts for both halves of the circle; none of the differing points is a reflection-fixed point.

~~~js
const gcd=(a,b)=>b?gcd(b,a%b):a,Q=388080;
let core=[[0,Q]];
for(let w=1;w<=12;w++){
 const out=[],q=Q/(14*w);
 for(let j=0;j<w;j++)for(const [a,b] of core){
  const A=Math.max(a,(14*j+1)*q),B=Math.min(b,(14*j+13)*q);
  if(A<=B)out.push([A,B]);
 }
 core=out;
}
const open=core.filter(([a,b])=>a<b);
function isolated(D,w){
 const L=Q*D, den=14*w, P=new Set(),H=new Map();
 function put(a,b){const g=gcd(a,b);let A=a/g,B=b/g,key=A+"/"+B;
  if(!P.has(key)){P.add(key);H.set(B,(H.get(B)||0)+1);}
 }
 for(let i=0;2*i<D;i++)for(const [a0,b0] of core){
  const a=a0+i*Q,b=b0+i*Q;if(a*2>L)break;
  if(a===b){const x=(a*w)%L;if(14*x>=L&&14*x<=13*L)put(a,L);continue;}
  // A positive core interval can yield a singleton only at a touching gate end.
  if((a*den)%L===0 && ((a*den/L)%14)===13)put(a,L);
  if((b*den)%L===0 && ((b*den/L)%14)===1)put(b,L);
 }
 return [[...H].sort(([a],[b])=>a-b).join(";"),[...P].sort().join(";")];
}

const groups=[
 [4,[13,39]], [5,[13,26,39,52]], [6,[13,65]], [7,[13,26,39,52,65,78]],
 [8,[13,39,65]], [9,[13,65]], [9,[26,52]], [10,[13,39]], [11,[13,39]]
];

const rr=[];
for(const [D,ws] of groups)for(let i=0;i<ws.length;i++)for(let j=i+1;j<ws.length;j++){
 const [u,w]=[ws[i],ws[j]],A=isolated(D,u)[1].split(";"),B=isolated(D,w)[1].split(";");
 const lift=s=>s.flatMap(k=>{const [a,d]=k.split("/").map(Number);return [[a,d],[d-a,d]];});
 rr.push([D,u,w,lift(A.filter(x=>!B.includes(x))),lift(B.filter(x=>!A.includes(x)))]);
}
function budgets(rr){
const g=(a,b)=>b?g(b,a%b):a,l=(a,b)=>a/g(a,b)*b,groups=[];
for(const [D,u,w] of rr){const hit=groups.find(e=>e.D===D&&e.W.includes(u));if(hit){if(!hit.W.includes(w))hit.W.push(w);}else groups.push({D,W:[u,w]});}
const mod=(x,L)=>(x%L+L)%L;
return groups.map(({D,W})=>{
 const dif=W.map(w=>w===W[0]?[[],[]]:rr.find(r=>r[0]===D&&r[1]===W[0]&&r[2]===w).slice(3));
 const points=dif.flat(2),den=[...new Set(points.map(x=>x[1]))];
 const L=2*den.reduce(l,14);let cuts=[0,L];
 for(const [a,d] of points)for(const e of [-1,1])cuts.push(mod(a*L/d+e*L/14,L));
 cuts=[...new Set(cuts)].sort((a,b)=>a-b);let phases=new Set();for(let j=0;j+1<cuts.length;j++){phases.add(cuts[j]);phases.add((cuts[j]+cuts[j+1])/2);}
 const qlist=new Set([1]);for(const d of den)for(const q of [...qlist])qlist.add(l(q,d));
 const all=[];
 for(const q of [...qlist].sort((a,b)=>a-b))for(const x of [...phases].sort((a,b)=>a-b)){
  const count=a=>a.filter(([n,d])=>q%d===0&&Math.min(mod(n*L/d-x,L),mod(x-n*L/d,L))*14>=L).length;
  const vec=dif.map(([a,b])=>count(b)-count(a));
  const v=[...new Set(vec)].map(k=>vec.reduce((s,x,i)=>s+(x===k?1<<i:0),0));
  if(v.length>1)all.push({q,phase:[x/g(x,L),L/g(x,L)],vec,v});
 }
 const F=(1<<W.length)-1;
 function tree(S,tests,memo){if((S&(S-1))===0)return {n:0,w:W[Math.log2(S)]};if(memo.has(S))return memo.get(S);let best={n:99};
 for(const t of tests){const k=t.v.map(x=>x&S).filter(Boolean);if(k.length<2)continue;const b=k.map(x=>tree(x,tests,memo));const n=1+Math.max(...b.map(y=>y.n));if(n<best.n)best={n,q:t.q,phase:t.phase,branches:b.map((y,j)=>[t.vec[Math.log2(k[j]&-k[j])],y])};}
 memo.set(S,best);return best;}
 const adaptive=tree(F,all,new Map());let non;
 function pick(S,start,left){if(!S.length)return [];if(!left)return null;for(let i=start;i<all.length;i++){
  const t=all[i],x=S.filter(([a,b])=>t.vec[a]===t.vec[b]);if(x.length===S.length)continue;const tail=pick(x,i+1,left-1);if(tail)return [{q:t.q,phase:t.phase},...tail];}return null;}
 let pairs=[];for(let a=0;a<W.length;a++)for(let b=a+1;b<W.length;b++)pairs.push([a,b]);
 for(let k=adaptive.n;k<=4;k++){non=pick(pairs,0,k);if(non)break;}
 let qmin=0, fixed;for(const q of [...qlist].sort((a,b)=>a-b)){
   const x=tree(F,all.filter(t=>t.q===q),new Map());if(x.n===adaptive.n){qmin=q;fixed=x;break;}
 }
 return {D,W,den,adaptive,non,qmin,fixed};
});}
const summary=budgets(rr).map(x=>[x.D,x.W,x.adaptive.n,x.qmin,x.non]);
if(JSON.stringify(summary)!==JSON.stringify([[4,[13,39],1,56,[{"q":56,"phase":[2,7]}]],[5,[13,26,39,52],2,70,[{"q":70,"phase":[1,7]},{"q":70,"phase":[3,14]}]],[6,[13,65],1,28,[{"q":28,"phase":[2,21]}]],[7,[13,26,39,52,65,78],3,98,[{"q":98,"phase":[0,1]},{"q":98,"phase":[6,49]},{"q":98,"phase":[13,49]}]],[8,[13,39,65],1,112,[{"q":112,"phase":[3,112]}]],[9,[13,65],1,42,[{"q":42,"phase":[13,63]}]],[9,[26,52],1,42,[{"q":42,"phase":[2,7]}]],[10,[13,39],1,28,[{"q":28,"phase":[19,140]}]],[11,[13,39],1,154,[{"q":154,"phase":[23,154]}]]]))throw Error('wrong class budgets');
~~~
