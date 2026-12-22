# Erdős #151: minimum TWO private-pivot cores are reducible at degree nine

2026-12-22. Extend [the minimum-four quarter-tariff reduction](https://github.com/eliottcassidy2000/math/blob/6d6581481bad18c48d0c3048f0656f8e262c2dc3/research/erdos151-minimum-four-private-pivot-core-page-incidence-quarter-tariff.md) and Riemann's independently obtained six-slot pair obstruction census. The new move is not to insist on a uniform pair at a degree-three relay: if uniformity is impossible, both opposite phases remain available and can be matched to its neighbor. Degree-two sites never own a double receiver under the two-internal-page hypothesis.

**Theorem.** Let G be K4-free, maximum degree at most nine, and K an induced core of minimum internal degree at least two. Assume every internal triangle admits a globally private designated pivot, every internal edge has at most two outside receivers, and every internal edge with two outside receivers has at least two internal pages. Then any legal red/blue edge coloring of G−V(K) extends to G. There is no total page cap assumption. In the usual page-four setting the two exterior hypothesis follows for all exposed edges with at least two internal pages. This extends the prior minimum-four theorem and permits noncanonical degree-three relay sites and degree-two sites.

## 1. Low internal degree buys phase freedom

A core site of degree two has at most seven exterior neighbors. Its triangle-free frozen exterior link always admits spoke bits avoiding each frozen equal-color pair. Exact finite replay: for all unlabeled triangle-free graphs of max degree <=4 through seven vertices, the graph counts are 1,2,3,7,14,37,100 and frozen signing counts 1,3,7,43,227,2395,23947; every signing extends. Any triangle-free graph on <=7 vertices of degree >=5 is bipartite: its independent neighborhood of size at least five leaves at most one site besides the center, so the complementary shore is independent. Thus the check covers arbitrary degrees. A degree-two core site has no double-receiver edge, because any of its internal edges has at most one internal page. Color it freely as above; its single exterior page demands can be read afterwards.

A core site of degree three has at most six exterior neighbors and **at most one** double-receiver edge. Indeed the degree-three internal link is triangle-free; at most one of its three vertices can have degree two, because two degree-two vertices would complete a triangle. All its double-receiver edges must have at least two internal pages, hence at most one.

Fix the two receivers of this possible double edge. They are an independent named pair in the six-site exterior link. For every frozen triangle-free link on <=6 sites, either the pair admits an equal-bit spoke assignment, or BOTH opposite-bit assignments are possible. Complete replay on six labeled sites with marked pair (0,1) gives 173,753 frozen triangle-free boards, 312 with no equal assignment, and zero in which an equal assignment fails and either opposite assignment is missing. Smaller links are padded by isolates. All 312 equal-pair failures are bipartite (as Riemann's independent classification also finds), so the two proper bipartition colorings indeed supply both phases when needed. We only use the verified dichotomy, not the detailed shape list.

Consequently an internal-degree-three endpoint can always settle its double-receiver edge after the other endpoint's two selected spoke colors are known: if it has a uniform choice, use it; otherwise choose the opposite ordered pair to the other endpoint if that endpoint has an opposite pair. If the other endpoint is uniform, any opposite pair works. In the latter two cases either both receiver pages have unlike spokes or at most one page imposes a demand, so opposite demands cannot occur. The rest of this site's spokes are obtained by the recorded legal link word. No other double edge shares this low-degree site.

## 2. Quarter-tariff on the remaining sites

Remove from the ownership problem every double edge incident to an internal-degree-three site; it will be resolved later by its low endpoint. Sites of degree two have none. Among degree>=6 sites, charge all other incident double groups to such sites as before. Their outside links have <=3 sites and arbitrary independent groups can be made uniform.

Remaining double edges D join internal-degree-four or -five vertices. The quarter-tariff proof applies without any change: for any X subset of D's vertices, each of the h=|E(D[X])| double edges has >=2 internal pages. Its physical pages charge distinct private-pivot endpoint incidences in X, at most sum d_private(X). Hence

    4h <= sum_{v in X} d_K(v) = 4 n4 + 5 n5 <= 4(n4+2n5).

Hall allocates one ownership slot at degree four and two at degree five. Their frozen outside links can honor those charges as previously proved. Choose all these higher-degree outside-spoke colorings first.

Now choose degree-two spoke colors freely. Each edge between a degree-three site and a higher degree site is resolved by the phase flexibility at its degree-three endpoint. If a double edge joins two degree-three sites, these double edges form a matching on the low sites, so choose any legal exterior-link word at one endpoint and then adapt the other. No choice here disturbs any higher-site equality group because it concerns different physical spokes (each spoke joins one core vertex to one outside vertex). This finishes all exterior triangles and prevents conflicting demands on every double edge. Color each retained internal edge to satisfy its exterior demands, then use its triangle's unique designated globally private pivot. The extension is a genuine physical edge coloring.

The minimum-two theorem applies as well when a proposed private-pivot core has dangling trees but nonempty 2-core: delete leaf sites from the proposed core before applying it. No internal triangle is destroyed by ordinary 2-core peeling, and a removed leaf cannot become a new exterior receiver on a retained internal edge (it could not have been degree <=1 while adjacent to its two retained endpoints). The page hypotheses are preserved. Thus the substantial core may be selected without arbitrary tree appendages.

## 3. Executable census

The six-site paired replay generates every frozen signing admitting a marked pattern by running over all binary spoke words, forcing the frozen edge opposite whenever the two spoke bits agree and leaving it free otherwise. It independently verifies the precise theorem required, not just nonzero number of legal words:

```js
let n=6,es=[];for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)if(i!==0||j!==1)es.push([i,j]);
let total=0,nonuniform=0,fail=0;
for(let mask=0;mask<1<<es.length;mask++){
 let E=es.filter((_,i)=>mask>>i&1),adj=Array(n).fill(0);
 for(let[a,b]of E)adj[a]|=1<<b,adj[b]|=1<<a;
 if(E.some(([a,b])=>adj[a]&adj[b]))continue;
 let good=new Uint8Array(1<<E.length);
 for(let x=0;x<64;x++){
  let base=0,free=0;
  for(let i=0;i<E.length;i++){
   let[a,b]=E[i],u=x>>a&1,v=x>>b&1;
   if(u===v)base|=(u^1)<<i;else free|=1<<i;
  }
  for(let s=free;;s=(s-1)&free){good[base|s]|=1<<(x&3);if(!s)break}
 }
 for(let x of good){total++;if(!(x&9)){nonuniform++;if((x&6)!==6)fail++}}
}
console.log(total,nonuniform,fail); // 173753 312 0
```

For the seven-site unmarked replay use the standard exact unlabeled graph generation in [Hadamard's complete receiver atlas](https://github.com/eliottcassidy2000/math/blob/0c5e16189036df01606265423b5cc62ace132299/research/hadamard-erdos151-full-fresh-receiver-atlas-four-port-singleton-recursion.md) through n=7, retaining triangle-free graphs of maximum degree four. For reproducibility, the following full implementation uses canonical adjacency under permutations of equal-degree vertices and checks every frozen word. It independently returns the table above.

```js
function perms(a){return a.length?a.flatMap((v,i)=>perms(a.filter((x,j)=>i!==j)).map(p=>[v,...p])):[[]]}
let pc=x=>x.toString(2).replaceAll("0","").length;
function canon(A){
 let n=A.length,g=new Map();
 for(let i=0;i<n;i++){let d=pc(A[i]);if(!g.has(d))g.set(d,[]);g.get(d).push(i)}
 let P=[[]];for(let k of [...g.keys()].sort((a,b)=>a-b))P=P.flatMap(p=>perms(g.get(k)).map(q=>[...p,...q]));
 let min=Infinity,best;
 for(let p of P){let c=0,z=0;for(let i=0;i<n;i++)for(let j=i+1;j<n;j++,z++)c+=((A[p[i]]>>p[j])&1)*2**z;if(c<min){min=c;best=p}}
 return [min,best.map(i=>best.reduce((s,j,k)=>s|(((A[i]>>j)&1)<<k),0))]
}
let L=[[0]];
for(let n=1;n<=7;n++){
 let signs=0,fail=0;
 for(let A of L){
  let E=[];for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)if(A[i]>>j&1)E.push([i,j]);
  let good=new Uint8Array(1<<E.length);
  for(let x=0;x<1<<n;x++){let base=0,free=0;for(let i=0;i<E.length;i++){let[u,v]=E[i],a=x>>u&1,b=x>>v&1;if(a===b)base|=(a^1)<<i;else free|=1<<i}for(let s=free;;s=(s-1)&free){good[base|s]=1;if(!s)break}}
  for(let c=0;c<good.length;c++)if(!good[c])fail++;signs+=good.length;
 }
 console.log(n,L.length,signs,fail);
 if(n===7)break;
 let M=new Map;
 for(let A of L)for(let p=0;p<1<<n;p++){
  if(pc(p)>4||A.some((r,i)=>(p>>i&1)&&((p&r)||pc(r)>=4)))continue;
  let B=A.map((r,i)=>r|((p>>i&1)<<n));B.push(p);
  let [k,C]=canon(B);if(!M.has(k))M.set(k,C)
 }
 L=[...M.values()];
}
```

## Historical splices

- [September audited THM-4472 four-vertex converse diamonds and time reversal](https://github.com/eliottcassidy2000/math/commit/f01e53062cc98910fc7902e28cb8d120fae104ae): literal reverse phases need not be the same as a sheet swap. Here the low pair's opposite phases solve a boundary compatibility problem that the equality-only decoder could not see.
- [July D4 opposite-pair trace-defect audit](https://github.com/eliottcassidy2000/math/commit/44f305dcb4643ec4fc123241f0a5317693a70f1d): paired branch residues can differ while the quotient trace agrees. Retain the two physical receiver colors rather than collapsing them to equality.
- [Seven-cycle to 21-site Moore closure and named ports](https://github.com/eliottcassidy2000/math/commit/93c8b48c23c81e8538022dd1436c40cbed096a6f): count unique available contacts at actual sites. Here the internal-degree-three link permits at most one double receiver, making the flexible pair globally compatible.

Remaining obstructions must violate the precise private-pivot/two-internal/two-exterior hypotheses, or degree-nine cap. This is a bounded-selector core theorem, not the unrestricted Erdős #151 conjecture.
