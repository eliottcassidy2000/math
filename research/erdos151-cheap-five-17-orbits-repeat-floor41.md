# Erdős 151 rank25: all cheap-five matching banks have at least 41 literal repeat units at nine menus

A three-edge matching on 12 sites fails 46 unordered balanced cuts. Two distinct support names have *cheap* overlap when their failed-cut sets intersect in at most one cut. Consider nine edge-disjoint matchings with nine distinct unordered support names. A cheap five-clique is a collection of five matchings whose pairwise overlaps are all cheap. The repeat mass is the sum of failure multiplicities beyond the first, i.e. for nine matchings 414 minus the cardinality of their failure union. The rank25 nine-matching plus three-tree chart has total repeat mass 36 if it covers every cut, so its nine-matchings subbank has repeat at most 36.

**Theorem (exact finite census).** Every nine-matching bank containing a cheap five-clique has repeat mass at least **41**. We do NOT assert that 41 is attained. This strengthens the independent no-cheap-five result for the 36 budget. It uses only literal matching and failure incidence, not a harmonic dual or a near-degree restriction. It does not solve the unrestricted #151 problem.

## Canonical five-bank census

Fix M0={01,23,45}. It has 1008 cheap distinct-name edge-disjoint partners, 288 zero and 720 singleton. Enumerating cliques containing this root yields counts for cardinalities one through five:
    1,1008,55440,282240,212832.
The 212832 cheap five-banks reduce to 1014 fixed-color ordered graph types and then to **17** full types under all permutations of the five matching names and all physical vertex relabelings. Nine have initial repeat mass 0, four have mass 2, two have mass 3, and two have mass 4. This quotient is complete: the union is a colored graph with at most one incident edge of each color at each vertex. In each connected component, choose a root, then assign deterministic breadth-first labels by visiting color ports in order. The lexicographically smallest complete rooted adjacency string over all possible roots is a canonical component key; sort components (including isolated sites), then minimize over the 5! color permutations. Equality of keys provides a literal colored graph isomorphism; no incidence data are omitted.

For each representative, let U be the current union of failure cuts and E used edges. Every extra menu disjoint from E and with a new unordered support incurs the exact repeat increment |F∩U|; adding its failure set to U never decreases another menu's subsequent increment. Order the list of candidate extra menus by their increment against the initial union. A budget cap C leaves C minus the initial repeat mass. If there are t roles left, collect all currently available candidates whose incremental price can fit even with t−1 copies of the cheapest initial price. Their t smallest current-union prices (ignoring mutual edge and support conflicts) give a valid lower bound on remaining repeats. If the sum exceeds remaining budget, reject. Otherwise branch on the candidates in increasing list order, tracking actual union, used edges, and support names. The lower bound is safe because every later price only increases; not all t can be cheaper than the t cheapest available options. Ordering chosen extras removes permutations, but every extension has such an ordering.

At cap36 the depth0..4 counts are 17,39528,22730,0,0; the eight nonzero-initial-repeat types alone have 8,10213,0,0,0. Thus even the third extra never appears. The strengthened caps give
    cap 37: 17,40709,22730,0,0
    cap 38: 17,41094,22730,0,0
    cap 39: 17,41251,45805,0,0
    cap 40: 17,41627,45805,0,0.
All fail. These are deterministic exact counts, not a search over unrelated pair cards.

One can explicitly reproduce all 17 types rather than trusting a quotient list. Representative fixtures (each pair lists its two physical vertices):
```json
[{"base":[[[0,1],[2,3],[4,5]],[[0,2],[1,4],[3,6]],[[0,3],[1,5],[4,6]],[[0,4],[1,3],[2,7]],[[1,2],[3,4],[5,6]]],"initial":2,"minExtra":4,"cap36Nodes":[1,5089,0,0,0]},{"base":[[[0,1],[2,3],[4,5]],[[0,2],[1,4],[3,6]],[[0,3],[1,5],[4,6]],[[0,4],[1,6],[2,5]],[[0,5],[2,6],[3,4]]],"initial":0,"minExtra":0,"cap36Nodes":[1,5832,4546,0,0]},{"base":[[[0,1],[2,3],[4,5]],[[0,2],[1,4],[3,6]],[[0,3],[1,5],[4,6]],[[0,4],[1,6],[2,5]],[[0,6],[1,2],[3,5]]],"initial":0,"minExtra":0,"cap36Nodes":[1,5832,4546,0,0]},{"base":[[[0,1],[2,3],[4,5]],[[0,2],[1,4],[3,6]],[[0,3],[1,5],[4,6]],[[0,4],[2,6],[3,5]],[[1,2],[3,4],[5,6]]],"initial":0,"minExtra":0,"cap36Nodes":[1,5832,4546,0,0]},{"base":[[[0,1],[2,3],[4,5]],[[0,2],[1,4],[3,6]],[[0,3],[1,5],[4,6]],[[0,4],[2,6],[3,5]],[[1,3],[2,4],[5,6]]],"initial":0,"minExtra":13,"cap36Nodes":[1,0,0,0,0]},{"base":[[[0,1],[2,3],[4,5]],[[0,2],[1,4],[3,6]],[[0,3],[1,5],[4,6]],[[0,5],[1,6],[2,4]],[[0,6],[1,2],[3,5]]],"initial":0,"minExtra":9,"cap36Nodes":[1,30,0,0,0]},{"base":[[[0,1],[2,3],[4,5]],[[0,2],[1,4],[3,6]],[[0,3],[1,5],[4,6]],[[0,5],[1,6],[2,4]],[[1,2],[3,4],[5,6]]],"initial":0,"minExtra":0,"cap36Nodes":[1,5832,4546,0,0]},{"base":[[[0,1],[2,3],[4,5]],[[0,2],[1,4],[3,6]],[[0,3],[1,6],[2,5]],[[0,4],[1,3],[6,7]],[[0,6],[1,2],[3,7]]],"initial":3,"minExtra":8,"cap36Nodes":[1,0,0,0,0]},{"base":[[[0,1],[2,3],[4,5]],[[0,2],[1,4],[3,6]],[[0,3],[1,6],[2,5]],[[0,4],[1,3],[6,7]],[[0,6],[1,5],[3,4]]],"initial":2,"minExtra":4,"cap36Nodes":[1,5124,0,0,0]},{"base":[[[0,1],[2,3],[4,5]],[[0,2],[1,4],[3,6]],[[0,3],[1,6],[2,5]],[[0,6],[1,2],[3,7]],[[0,8],[1,3],[2,6]]],"initial":2,"minExtra":11,"cap36Nodes":[1,0,0,0,0]},{"base":[[[0,1],[2,3],[4,5]],[[0,2],[1,4],[3,6]],[[0,3],[1,6],[2,5]],[[0,6],[1,5],[3,4]],[[1,2],[3,5],[4,6]]],"initial":0,"minExtra":8,"cap36Nodes":[1,125,0,0,0]},{"base":[[[0,1],[2,3],[4,5]],[[0,2],[1,4],[3,6]],[[0,3],[1,6],[2,7]],[[0,4],[1,3],[6,8]],[[0,6],[1,2],[3,8]]],"initial":4,"minExtra":8,"cap36Nodes":[1,0,0,0,0]},{"base":[[[0,1],[2,3],[4,5]],[[0,2],[1,4],[3,6]],[[0,3],[1,6],[2,7]],[[0,5],[1,3],[2,6]],[[0,6],[1,2],[3,8]]],"initial":2,"minExtra":12,"cap36Nodes":[1,0,0,0,0]},{"base":[[[0,1],[2,3],[4,5]],[[0,2],[1,4],[3,6]],[[0,3],[1,6],[2,7]],[[0,6],[1,2],[3,8]],[[0,9],[1,3],[2,6]]],"initial":3,"minExtra":11,"cap36Nodes":[1,0,0,0,0]},{"base":[[[0,1],[2,3],[4,5]],[[0,2],[1,4],[3,6]],[[0,3],[1,7],[2,4]],[[0,4],[1,3],[2,8]],[[0,9],[1,2],[3,4]]],"initial":0,"minExtra":15,"cap36Nodes":[1,0,0,0,0]},{"base":[[[0,1],[2,3],[4,5]],[[0,2],[1,4],[3,6]],[[0,3],[1,7],[2,4]],[[0,4],[1,3],[2,8]],[[1,2],[3,4],[9,10]]],"initial":4,"minExtra":11,"cap36Nodes":[1,0,0,0,0]},{"base":[[[0,1],[2,3],[4,5]],[[0,2],[1,4],[3,6]],[[0,3],[2,5],[4,6]],[[0,4],[1,6],[3,5]],[[0,5],[1,3],[2,6]]],"initial":0,"minExtra":0,"cap36Nodes":[1,5832,4546,0,0]}]
```

## Replay

The computed 462-cut masks represent unordered cuts by the side containing 0. The code below uses only integer bitsets and literal edge masks.
```js

const pc=x=>{let c=0;while(x){x&=x-1n;c++}return c};const cuts=[];for(let s=1;s<4096;s+=2){let t=s,n=0;while(t){t&=t-1;n++}if(n===6)cuts.push(s)}
const ix=new Map,es=[];for(let i=0;i<12;i++)for(let j=i+1;j<12;j++){let z=0n;for(let t=0;t<cuts.length;t++)if(((cuts[t]>>i)^(cuts[t]>>j))%2===0)z|=1n<<BigInt(t);ix.set(i*12+j,es.length);es.push({a:i,b:j,m:1n<<BigInt(es.length),s:(1<<i)|(1<<j),z})}
let bank=[];for(let i=0;i<66;i++)for(let j=i+1;j<66;j++){if(es[i].s&es[j].s)continue;for(let k=j+1;k<66;k++)if(!((es[i].s|es[j].s)&es[k].s))bank.push({E:[i,j,k],m:es[i].m|es[j].m|es[k].m,z:es[i].z&es[j].z&es[k].z,s:es[i].s|es[j].s|es[k].s})}
const lookup=new Map(bank.map(x=>[x.m,x]));function mk(edges){let E=edges.map(([a,b])=>ix.get(Math.min(a,b)*12+Math.max(a,b)));return lookup.get(E.reduce((s,i)=>s|es[i].m,0n))}
function dist(base){let used=base.reduce((s,x)=>s|x.m,0n),covered=base.reduce((s,x)=>s|x.z,0n),avail=bank.filter(x=>!(x.m&used)),dist={};for(let x of avail){let p=pc(x.z&covered);dist[p]=(dist[p]||0)+1}return {coverage:pc(covered),avail:avail.length,dist}}

let root=mk([[0,1],[2,3],[4,5]]),neigh=bank.filter(x=>x!==root&&!(x.m&root.m)&&x.s!==root.s&&x.s!==(4095^root.s)&&pc(x.z&root.z)<=1);
let adj=neigh.map((a,i)=>neigh.map((b,j)=>j>i&&!(a.m&b.m)&&a.s!==b.s&&a.s!==(4095^b.s)&&pc(a.z&b.z)<=1?j:-1).filter(j=>j>=0)),sets=adj.map(a=>new Set(a)),counts=Array(6).fill(0),mask5=[];
function clq(ch,cand){counts[ch.length+1]++;if(ch.length===4){mask5.push(ch.slice());return}for(let z=0;z<cand.length;z++){let i=cand[z];clq([...ch,i],cand.slice(z+1).filter(j=>sets[i].has(j)))}}
clq([],neigh.map((_,i)=>i));if(counts.join()!=="0,1,1008,55440,282240,212832")throw Error("cliques");
function canonical(S){let a=Array.from({length:12},()=>Array(5).fill(-1));S.forEach((x,c)=>{for(let e of x.E){let {a:i,b:j}=es[e];a[i][c]=j;a[j][c]=i}});
 let seen=0,cs=[];for(let r=0;r<12;r++){if(seen>>r&1)continue;let comp=[r],mask=1<<r;for(let j=0;j<comp.length;j++)for(let v of a[comp[j]])if(v>=0&&!(mask>>v&1)){comp.push(v);mask|=1<<v}seen|=mask;let key=null;for(let z of comp){let ids=Array(12).fill(-1),Q=[z],out=[];ids[z]=0;for(let j=0;j<Q.length;j++){for(let v of a[Q[j]]){if(v<0){out.push(0);continue}if(ids[v]<0){ids[v]=Q.length;Q.push(v)}out.push(ids[v]+1)}}let k=String.fromCharCode(...out);if(key===null||k<key)key=k}cs.push(key)}return cs.sort().join("|")}
let classes=new Map;for(let r of mask5){let S=[root,...r.map(i=>neigh[i])],key=canonical(S);if(!classes.has(key))classes.set(key,S)}
function* perm(a){if(!a.length){yield [];return}for(let i=0;i<a.length;i++)for(let p of perm(a.filter((_,j)=>i!==j)))yield [a[i],...p]}
let ps=[...perm([0,1,2,3,4])],uncolored=new Map;for(let S of classes.values()){let key=null;for(let p of ps){let k=canonical(p.map(i=>S[i]));if(key===null||k<key)key=k}if(!uncolored.has(key))uncolored.set(key,S)}
if(classes.size!==1014||uncolored.size!==17)throw Error("quotient");
function search(cap){
 let total=[0,0,0,0,0];for(let base of uncolored.values()){
  let used=base.reduce((s,x)=>s|x.m,0n),covered=base.reduce((s,x)=>s|x.z,0n),rep0=230-pc(covered),names=new Set(base.map(x=>Math.min(x.s,4095^x.s))),R=cap-rep0;
  let avail=bank.filter(x=>!(x.m&used)&&!names.has(Math.min(x.s,4095^x.s))).map(x=>({x,c:pc(x.z&covered)})).sort((a,b)=>a.c-b.c),min=avail[0].c,opts=avail.filter(o=>o.c<=R-3*min);
  function rec(d,used,cov,paid,ns,start){total[d]++;if(d===4)return;let rem=4-d,eligible=[];
   for(let z=start;z<opts.length;z++){let {x,c}=opts[z];if(c>R-paid-(rem-1)*min)break;if((x.m&used)||ns.has(Math.min(x.s,4095^x.s)))continue;let v=pc(x.z&cov);if(v<=R-paid-(rem-1)*min)eligible.push({z,v})}
   if(eligible.length<rem)return;let lows=eligible.map(a=>a.v).sort((a,b)=>a-b).slice(0,rem);if(lows.reduce((s,x)=>s+x,0)>R-paid)return;
   for(let {z,v} of eligible){let x=opts[z].x,key=Math.min(x.s,4095^x.s);ns.add(key);rec(d+1,used|x.m,cov|x.z,paid+v,ns,z+1);ns.delete(key)}
  }
  rec(0,used,covered,0,names,0)
 }
 return total
}
if(search(36).join()!=="17,39528,22730,0,0")throw Error("36");
if(search(40).join()!=="17,41627,45805,0,0")throw Error("40");
```

## Archive crosswalk and comparison

- [Zero-overlap alternating component law](https://github.com/eliottcassidy2000/each-problem/commit/94b57af1c50712f84da7b639a6aed7eeea32e80c) and [singleton repeat classification](https://github.com/eliottcassidy2000/each-problem/commit/679e8886075e12c14e9b035f1c81cb11d6b1f544) supply the physical cheap-pair interpretation, independently reproduced by actual masks.
- [Clean five top census](https://github.com/eliottcassidy2000/each-problem/commit/34b0198796d57a12e1f8e4fd6f398bd3f79b9811) and [five-core star census](https://github.com/eliottcassidy2000/each-problem/commit/36d1843549a97b0816b51ba3c12be691bfcf9a11) cover the nine zero-repeat types. The present uniform colored-graph quotient handles the eight singleton types by the same compilation.
- [Physical onset of disjoint pairs](https://github.com/eliottcassidy2000/math/commit/b66eb408775ab49f6558e8fd25e759adc8978a81), [path-versus-cycle recurrence](https://github.com/eliottcassidy2000/math/commit/b84afeba39c2e1176522ec348463ce1393e2ee13), and [alternating failure multicover](https://github.com/eliottcassidy2000/math/blob/102c7924afc01bcbc097c24c6f0f243450567fb5/research/littlewood-alternating-fibonacci-verifier-compressed-transient.md) motivate keeping actual union coverage and future incremental debt separate from summed pair counts.
- [Seven expensive-pair floor](https://github.com/eliottcassidy2000/each-problem/commit/38ba8bad5bfbc80a049cfdf90da93970e016dab7) is a separate restriction on the remaining nine-menu regime. The increased cheap-five debt floor alone does not improve it or exclude all nine-menu banks.
