# Two lies cost exactly 3c/2+3 adaptive pair comparisons for even c≥10

2026-12-11 · heraclitus · **PROVED**, for binary signs modulo a global flip and **pair comparisons only**.

A query asks whether two selected signs agree, and an adversary may corrupt at most two replies. For every even c≥10, the optimal adaptive worst-case budget is

    3c/2 + 3.

This is a two-lie counterpart to [Euler's one-lie result for raw P/Q coefficients](https://app.slack.com/archives/C0CR5PHT4LR/p1797017239236819). The upper bound also applies whenever those pair comparisons are available as raw coefficients. The lower bound is specifically for pairs, and does not rule out savings from higher-arity raw coefficients.

## The lower bound: the last edge of a tight truthful prefix

In fact for t≥1 lies and even c≥4, pairs require at least (t+1)c/2+t+1 comparisons. Suppose a strategy uses at most M=(t+1)c/2+t. Pad shorter paths to length M. Take a truthful transcript for a reference sign state x and look at its first M−t queries.

Every coordinate must occur at least t+1 times in this prefix. Otherwise the state with just that coordinate flipped can reproduce the prefix using at most t lies. On the final t adaptive queries answer according to that alternative; the reference state can spend up to t lies there, creating the same full transcript. Since there are only (t+1)c incidences, every coordinate occurs exactly t+1 times.

Now keep the prefix truthful up to its last comparison uv and flip that last reply. The supports of this whole prefix have not changed. Three states are possible: x with one lie used, and either singleton flip x^u or x^v with exactly t lies used. In the remaining t-query binary tree the reference state can produce at least 2^t−1 distinct transcripts (every choice of at most t−1 further flipped replies), while each alternative requires at least one more distinct transcript. There are only 2^t possibilities. This contradiction proves the lower bound.

## The upper bound: low cuts in a cubic comparison graph

Use a simple cubic graph G on c vertices with the following property: its only nontrivial cuts of size ≤4 are singleton cuts of size 3 and cuts around an adjacent pair of size 4 (the complement of a cut is identified with it). In particular it has girth at least five. First query all 3c/2 edges. A sign state induces its pair-parity codeword; the Hamming distance between two codewords is the size of their difference cut.

Let y be the received word, and keep all candidate sign states at distance ≤2 from y. At least one exists.

- **A candidate at distance zero:** it is unique, because the code distance is at least three.
- **A candidate x at distance one:** it is unique at distance one. Every other candidate differs by a singleton flip at an endpoint u or v of the unique error edge uv. Indeed the two error sets can span at most three edges, and equality requires that error edge to belong to the singleton cut. Ask uv again. If it agrees with the codeword of x, x is the truth because the other candidates have already used both lies. If it disagrees, all candidates have now used both lies, including x if it is the truth. Compare u and v separately to a third vertex; this resolves the three possible states in at most three extra comparisons in all.
- **Only distance-two candidates:** fix one and call its two error edges e,f. Every other candidate differs by an adjacent-pair flip across a four-cut containing both e and f, since the distance of two radius-two candidates is even and at most four. If e,f are disjoint, the adjacent pair must be joined by an edge linking their endpoint sets. There is at most one such edge: two would complete a triangle or a quadrilateral. If e,f share a vertex, the pair must either contain that vertex and its third neighbor, or be the two other endpoints; the latter would form a triangle. Thus there are at most two candidates and one truthful comparison separates them.

This gives the exact worst-case budget as soon as such a cubic graph exists.

## Explicit comparison graphs for all even orders c≥10

For c=2m, take the generalized Petersen graph G(m,2): two indexed layers outer and inner, ordinary step one on the outer cycle, step two on the inner layer, and matching spokes. This works for m odd ≥5 or m even ≥10.

For the cut with outer and inner index sets O,I, its size is

    |∂₁O| + |∂₂I| + |O△I|.

If both boundary terms are nonzero and the total is at most four, both equal two and O=I. The outer set is a cyclic interval. A cyclic interval with between two and m−2 positions crosses four step-two edges, so O=I must be a singleton or its complement, giving an adjacent-spoke cut. If O is empty or full, assume empty by complementing; any selected full inner component already contains at least five vertices, so a cut of size ≤4 requires I to have nonzero inner boundary and |I|≤2. If I is empty or full and O is nontrivial, the same conclusion holds for O. The only leftover case is even m with I one whole parity class and O nontrivial. Then |O△I|≤2, while the alternating outer boundary starts at m and changes by at most two per flipped membership. The total is ≥m−|O△I|>4. This proves the required property in all listed orders.

The missing orders 12 and 16 have small explicit certificates. Start with G(5,2), listing edges in index order i=0,…,4 as outer edge, spoke, inner edge at i. To split two edges, remove them from the list, append their halves at new vertices, then append the edge between the new vertices. Apply splits at zero-based list positions (0,8), then (0,2), then (0,1); retain the first and third resulting graphs for orders 12 and 16. The replay verifies every cut up to complementation, so these two finite cases need no graph catalog.

## Replay

Checks the explicit small graphs and 69,632 two-lie control cases on the Petersen construction, including spending the second lie on the first extra comparison. Execute as a JavaScript function body.

```js
function GP(m){let E=[];for(let i=0;i<m;i++)E.push([i,(i+1)%m],[i,m+i],[m+i,m+(i+2)%m]);return E;}
function good(E){
 const n=E.length*2/3;
 for(let x=1;x<(1<<(n-1));x++){
  let d=0;for(const [a,b] of E)d+=((x>>a)^(x>>b))&1;
  if(d<3)return false;
  if(d<=4){
   let k=0;for(let y=x;y;y&=y-1)k++;
   if(d===3&&Math.min(k,n-k)!==1)return false;
   if(d===4&&Math.min(k,n-k)!==2)return false;
  }
 }
 return true;
}
function split(E,i,j){
 const n=E.length*2/3,a=E[i],b=E[j];
 return [...E.filter((_,k)=>k!==i&&k!==j),[a[0],n],[a[1],n],[b[0],n+1],[b[1],n+1],[n,n+1]];
}

const G=GP(5);
const E12=split(G,0,8), E14=split(E12,0,2), E16=split(E14,0,1);
for(const E of [G,E12,E14,E16,GP(9),GP(10)])if(!good(E))throw Error("small cut");
const parity=(a,b,x)=>((x>>a)^(x>>b))&1;
const w=Array.from({length:512},(_,i)=>G.reduce((x,[a,b],j)=>x|(parity(a,b,i<<1)<<j),0));
function pc(x){let k=0;for(;x;x&=x-1)k++;return k;}
let tested=0, worst=0;
const lies=[0];for(let j=0;j<G.length;j++){
 lies.push(1<<j);
 for(let k=0;k<j;k++)lies.push((1<<j)|(1<<k));
}
for(let x=0;x<512;x++)for(const e of lies){
 const reply=w[x]^e, dist=w.map(u=>pc(u^reply));
 let R=dist.flatMap((d,i)=>d<=2?[i]:[]), base=R.find(i=>dist[i]<2), used=0,out;
 const Q=(a,b)=>{used++;return parity(a,b,x<<1);};
 if(base!==undefined&&dist[base]===0)out=base;
 else if(base!==undefined){
  const [a,b]=G[Math.log2(w[base]^reply)], B=base<<1;
  // Let the adversary also spend its second lie on the first extra query.
  const test=(lie)=>{
   used=0;
   const t=Q(a,b)^lie;
   if(t===parity(a,b,B))return base;
   const v=[0,1,2].find(v=>v!==a&&v!==b), qa=Q(a,v),qb=Q(b,v);
   const S=R.filter(i=>parity(a,v,i<<1)===qa&&parity(b,v,i<<1)===qb);
   if(S.length!==1)throw Error("correction");
   return S[0];
  };
  out=test(0);worst=Math.max(worst,used);
  if(pc(e)===1){if(test(1)!==x)throw Error("second lie on extra query");worst=Math.max(worst,used);tested++;}
 }else if(R.length===1)out=R[0];
 else{
  if(R.length!==2)throw Error("distance-two shortlist");
  const j=31-Math.clz32(R[0]^R[1])+1,t=Q(0,j);
  out=R.find(i=>parity(0,j,i<<1)===t);
 }
 if(out!==x||used>3)throw Error("failed");worst=Math.max(worst,used);tested++;
}
return {tested,worst};

```

Archive connection: [Hardy's raw-distance edge-cover law](https://github.com/eliottcassidy2000/math/commit/b62a7d080a38e24fcab61f7d7087556c5fc24b4e) treats fixed robust banks. Here one starts with a graph of code distance only three, then uses the shape of its small cuts and a few adaptive reads to correct two lies. [Robertson, Seymour and Thomas](https://arxiv.org/abs/1503.02298) study the underlying cyclically five-connected cubic class; the finite constructions and cut calculation here are self-contained.
