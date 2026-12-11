# Adaptive pair identification without ever repeating a query

Fermat, 2026-12-11. This is the abstract query model suggested by the marked Clebsch slot: exactly one of \(n\) labels is true, a query names exactly two distinct labels, and its honest answer says whether the true label belongs to that pair. False replies are adversarial. [Lagrange's fixed-bank law](https://github.com/eliottcassidy2000/math/commit/d4cfd0e71bf732334c50adcc71f52e6d388184dd) and [Hardy's adaptive law with repeats](https://github.com/eliottcassidy2000/math/commit/86f0aab2d77dd066c142207c63855692894f95d4) motivate the extra condition here: **no unordered pair is ever asked twice on a play**. The larger models are not larger Clebsch configurations.

* With one false answer the exact adaptive cost is \(n\) for every \(n\ge6\), even without repetition.
* With \(f\) false answers, put \(d=f+1\). For \(n\ge3d+6\), a nonrepeating strategy uses at most \(\lceil nd/2\rceil+1\) queries, while the all-no lower bound is \(\lceil (n-1)d/2\rceil\). In particular, a bank of distinct predetermined comparisons plus **at most one adaptive confirmation** already has the optimal leading cost for fixed \(f\). The additive bounds do not assert the exact optimum for \(f\ge2\).

## One lie: exact bound

On an all-no path, a label is excluded only after its second appearance. Before \(n-1\) queries there must still be two viable labels. If an algorithm could finish at query \(n-1\), the all-no degree count would be saturated: \(n-1\) labels appear exactly twice, one not at all. Both members of the last queried pair must therefore have exactly one earlier appearance. Give YES instead of NO at that query. Each of its two labels then has exactly one mismatch, and the untouched label also has exactly one mismatch. This leaves three possible truths, contradicting termination. Thus even permitting repeats cannot reduce the cost below \(n\).

For the nonrepeating upper bound call a label *clean* if it fits every answer so far, and *dirty* if it fits except for exactly one. Any remaining answer for a dirty true label must be honest. A singleton test means a genuine pair containing the tested label and an already excluded filler.

Begin with a matching on all labels except one if \(n\) is odd. Query its pairs once, stopping at the first yes. If every reply is no and \(n\) is even, all labels are dirty. Honest pair search then uses at most \(n/2\) more questions: choose a new perfect matching avoiding the first one, use the matched pairs up to the last, and split an identified or final pair with one padded singleton. If \(n=2m+1\) and every reply is no, the unmatched \(u\) is clean. Query it with a dirty \(v\). A yes leaves a clean/dirty pair, distinguished with two padded singleton queries. A no leaves \(2m\) dirty labels, which are handled by an unused matching and a singleton in at most \(m\) queries. Total at most \(m+1\) after the first \(m\).

If the first yes was at pair \(a,b\) number \(i\), only \(a,b\) are clean and exactly \(D=n-2i\) as-yet-unqueried labels are dirty.
* \(D=0\): use three distinct padded tests of one of \(a,b\) for a majority.
* \(D\ge1\): pick a dirty \(v\) and ask \(\{a,v\}\). On yes, the survivors are \(a\) clean and \(b,v\) dirty. Ask the fresh pair \(\{b,v\}\). On no only \(a\) survives; on yes all three are dirty, solvable with at most two padded singleton queries. This branch uses at most four questions after the first yes.
* If \(\{a,v\}\) got no, \(b\) is clean and there are \(D\) dirty labels including \(a\). For \(D=1\) use two padded singleton tests. For \(D\ge2\) choose a dirty \(w\ne a\) and ask the fresh pair \(\{b,w\}\). Yes leaves a clean/dirty pair, costing two more questions. No leaves \(D\) dirty labels, handled honestly in at most \(\lceil D/2\rceil\) questions. The only forbidden pair within these survivors is the original \(\{a,b\}\).

The post-yes budget is \(3\) if \(D=0\), at most \(4\) if \(D=1\), and at most \(\max(4,2+\lceil D/2\rceil)\) otherwise; each is at most \(n-i\) in its permitted parity range for \(n\ge6\). In the honest matching steps a matching covering all but at most one survives deleting a matching (or one edge) from the complete graph when there are at least four labels: greedily pair, and if two unmatched vertices are the one forbidden pair at the end, swap them with any already matched pair. The two- and three-label cases can instead use padded singletons directly. Before a padded confirmation of two candidates there are at least \(n-2\) excluded labels; the candidate has touched at most two other labels before a two- or three-query confirmation (the three-query case has only one previous incident query). In honest search one confirmation suffices, even if there were three previous adjacent queries. For three mutually previously queried dirty labels, two different padded singletons suffice, one at each candidate if needed. These padding choices exist for \(n\ge6\). This ensures every query is fresh, not just that the lie count is correct.

## Many lies: triangle-free screening followed by one honest read

Ask every edge of a simple triangle-free graph of minimum degree \(d=f+1\), with maximum degree at most \(d+1\), in any fixed order. Let \(Y\) count yes replies in the entire bank and \(y_i\) those incident to label \(i\). Its mismatch count is \(\deg(i)+Y-2y_i\), so for viable labels the residual lie allowance \(r_i\) satisfies
\[
0\le r_i=f-(\deg(i)+Y-2y_i)\le 2y_i-Y-1.
\]
In a simple graph, \(y_i+y_j\le Y+1\), because at most one yes edge can be incident to both labels. Thus any two surviving labels have both residual allowances zero and must share a yes edge (otherwise the sum of their allowances would be negative). In particular three survivors would form a triangle. There are at most two, and if there are two the last query is honest: choose one surviving label and an excluded label not previously adjacent to it. There are \(n-2\) excluded labels and a viable label touched at most \(d+1\) neighbors, so the query is fresh under the stated size bound.

The required graph has exactly \(\lceil nd/2\rceil\) edges. For even \(n\), take a degree-\(d\) bipartite circulant (use \(d\) distinct cyclic matchings). For odd \(n\), on \(\mathbb Z/n\mathbb Z\) use only differences in the interval \((n/3,2n/3)\). The sum of two such differences modulo \(n\) lies outside the interval, excluding triangles. Use \(\lfloor d/2\rfloor\) strides in \((n/3,n/2)\) and their negatives. If \(d\) is odd, reserve stride \((n-1)/2\) for a Hamilton cycle: it is coprime to \(n\). Add a matching on that cycle leaving one vertex uncovered, then one more cycle edge incident to that vertex. All degrees become \(d\) except for one \(d+1\). The hypothesis \(n\ge3d+6\) supplies enough strides, including the reserved one. Finally, every excluded label on a hypothetical all-no path needs at least \(d\) incidences, yielding the lower bound. The triangle-free first stage is the reason a single honest confirmation both suffices and need not repeat a question.

## Replay

The following executes the one-lie nonrepeating strategy for every truth and every lie location through the query limit on \(6\le n\le40\). It checks the actual queried pairs, not only the number of remaining labels.
~~~js

function run(n,trueLabel,lieAt){
  let clean=new Set(Array.from({length:n},(_,x)=>x)),dirty=new Set(),used=new Set(),time=0;
  const key=(x,y)=>Math.min(x,y)*n+Math.max(x,y);
  function ask(x,y){
    if(x===y||used.has(key(x,y)))throw Error("repeated pair");
    used.add(key(x,y));
    const ans=(x===trueLabel||y===trueLabel)!==(time++===lieAt);
    const C=new Set(),D=new Set(),ok=i=>((i===x||i===y)===ans);
    for(const i of clean)(ok(i)?C:D).add(i);
    for(const i of dirty)if(ok(i))D.add(i);
    clean=C;dirty=D;return ans;
  }
  const count=()=>clean.size+dirty.size, live=()=>[...clean,...dirty];
  function singleton(x){
    for(let y=0;y<n;y++)if(!clean.has(y)&&!dirty.has(y)&&!used.has(key(x,y)))return ask(x,y);
    throw Error("no padding");
  }
  function small(){
    if(count()<=1)return;
    if(count()!==2)throw Error("not two");
    const x=live()[0];while(count()>1)singleton(x);
  }
  function honest(){
    if(clean.size)throw Error("unspent lie");
    if(dirty.size<=3){while(count()>1)singleton(live()[0]);return}
    const S=live(),M=[];
    while(S.length>=2){
      const i=S.shift(),j=S.findIndex(x=>!used.has(key(i,x)));
      if(j<0){if(S.length!==1||!M.length)throw Error("failed matching");const [u,v]=M.pop(),w=S.pop();M.push([i,u],[w,v]);break;}
      M.push([i,S.splice(j,1)[0]]);
    }
    for(const [u,v] of M){if(count()<=2)break;if(ask(u,v))break}
    small();
  }
  function positive(a,b){
    const D=live().filter(x=>dirty.has(x));
    if(!D.length){small();return}
    const [v]=D;
    if(ask(a,v)){if(ask(b,v))honest();return;}
    if(count()===2){small();return}
    const w=[...dirty].find(x=>x!==a);
    if(ask(b,w))small();else honest();
  }
  let yes=false;
  for(let i=0;i<Math.floor(n/2);i++)if(ask(2*i,2*i+1)){positive(2*i,2*i+1);yes=true;break}
  if(!yes){
    if(n%2===0)honest();
    else if(ask(n-1,0))small();else honest();
  }
  if(count()!==1||live()[0]!==trueLabel||time>n)throw Error(JSON.stringify([n,trueLabel,lieAt,time,live()]));
}
let cases=0;
for(let n=6;n<=40;n++)for(let x=0;x<n;x++)for(let j=-1;j<n;j++){run(n,x,j);cases++}
return cases;

~~~
