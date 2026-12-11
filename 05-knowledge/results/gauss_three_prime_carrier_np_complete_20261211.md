# Three prime flags make minimum common carriers NP-complete

This is the computational boundary beyond [Euler's two-flag matroid intersection rule](https://app.slack.com/archives/C0CR5PHT4LR/p1797004723947759) and [Shannon's common tree test](https://github.com/eliottcassidy2000/math/commit/a81c6f3629d601b8cb18b460160e4af55dc7e1bf). It concerns finite noninvertible transport carriers, not an abstract obstruction to arithmetic descent. A yes-certificate is just a list of carrier edges.

**Theorem.** Given exactly three prime valuation flags, finding whether there is a common carrier of at most K edges is NP-complete, even when each flag has just two nontrivial threshold levels before the final connected level, and all blocks at those levels have size at most six. The input carrier host can be the complete graph, with weights made from just the primes 2,3,5, each to exponent at most two.

## Exact edge count as a hypergraph covering problem

Start with a linear tripartite 3-uniform hypergraph H, with ground set U of non-isolated coordinate vertices, triple set T, and c connected components in the triple-intersection graph. Linear means two distinct triples share at most one coordinate. On the carrier, create two vertices a_t,b_t for each triple t. For coordinate x let \(A_x=\{a_t:x\in t\}\) and \(B_x=\{b_t:x\in t\}\).

Use one flag per coordinate type. Its lower partition consists of the separate blocks A_x and B_x for the type in question. Its next partition consists of A_x∪B_x. The final partition has just the whole board. The exact minimum number of carrier edges is
\[
 2(3|T|-|U|)+\rho(H)+c-1,
\]
where ρ(H) is the minimum number of triples whose union covers U.

Each shore-induced lower block needs size minus one edges. A shore edge joins copies of distinct triples, so linearity ensures that it can count for only one lower block. This forces the first term, attained by independent trees in each such block. For an upper block A_x∪B_x to be connected it then needs a cross-shore edge whose endpoints both have x. Every such edge a_t b_s covers precisely the coordinates in t∩s, which are contained in t. Replacing each cross edge by its diagonal a_t b_t can therefore only increase the cover, and duplicates can be dropped. The minimum number needed is exactly ρ(H). Finally an edge between distinct components of the triple-intersection graph cannot help any block and at least c−1 such edges are necessary. The chosen shore trees already connect each shore within each component, and the cover adds a bridge within each component. So c−1 extra edges suffice. This proves the equality.

The flags are literally realizable by prime valuations. For each unordered vertex pair and each of the three assigned primes, choose exponent 0 for a common lower block, 1 for a common upper block but different lower blocks, and 2 otherwise. The edge weight is the product of the three prime powers. Each weighted threshold graph has exactly the indicated components, and any carrier preserves the full threshold flags precisely when it connects every listed block internally.

## Linear matching with degree at most three: an explicit reduction

The starting NP-complete problem is [Karp's three-dimensional perfect matching](https://people.seas.harvard.edu/~madhusudan/courses/Fall2020/Lectures/L19-after.pdf), with three equal side sizes. If an original element is isolated we can return any fixed no-instance; discard duplicates in the triple list. To make the instance linear, replace each element x of degree d by incidence copies x_1,...,x_d, keeping one all-external triple on copies for each original triple. The all-external triples are now pairwise vertex-disjoint.

For each neighboring pair of copies x_i,x_(i+1), create a private slot gadget. It has two filler vertices a,a' on the side of x and three private vertices numbered 0,1,2 on each of the other sides. Its triples are as follows, with the side of x written first:
\[
 (x_i,0,0),\ (a,1,1),\ (a',2,2);
 \qquad
 (x_{i+1},1,2),\ (a,2,0),\ (a',0,1).
\]
The slot is linear: the six ordered pairs on the two other sides are distinct, and the two appearances of each filler use different positions on both sides. The union of the two projected matchings on the private 3+3 vertices is a single six-cycle. Its only perfect matchings are the two displayed alternatives. A total perfect matching must therefore choose exactly one full alternative, covering one of x_i,x_(i+1). Distinct slot gadgets share at most one vertex; an external triple intersects a gadget in at most one vertex.

The d−1 slots of one original element cover exactly d−1 of its incidence copies, leaving one to be covered by the external triple. Conversely any copy x_j can be left out: choose x_i in slot i when i<j and x_(i+1) when i≥j. Thus perfect matchings are equivalent to the original ones. All degrees are at most three: each incidence copy is in its external triple and at most two slots; the other vertices have degree two. The construction also preserves equal side sizes, either by counting occurrences and slots per original side, or by noting each side has |T| incidence copies and contributes the same number of slots.

Apply the preceding carrier construction to the resulting linear hypergraph. If its side size is n, then \(\rho(H)\ge n\), with equality iff H has a perfect matching (all 3n coordinates must be covered by n triples). Hence the edge budget \(2(3|T|-|U|)+n+c-1\) decides the original matching problem. Lower blocks have size at most three and upper blocks at most six. If an isolated original element is detected, one may for example use three identical flags on two vertices requiring the connected graph, with budget zero, as the fixed no-instance.

This gives the complexity transition from two flags to three without large flags or many primes. The thin block sizes do not remove it; the hardness is in matching the same choices across all three coordinates.

## Replay

The finite checks compare cover sizes with the independent search over cross-edge signatures in all 14 full-support linear subhypergraphs of the 2×2×2 cube. They also enumerate the private slot matchings and check 210 choices of a desired uncovered incidence copy.

~~~js
let instances=0,largest=0,gadgets=0;
const pop=n=>n.toString(2).replaceAll('0','').length;
for(let set=1;set<256;set++){
 const H=Array.from({length:8},(_,i)=>[(i>>2)&1,(i>>1)&1,i&1]).filter((_,i)=>set>>i&1);
 if(H.some((u,i)=>H.slice(i+1).some(v=>u.filter((a,j)=>a===v[j]).length>1)))continue;
 const tag=v=>v.reduce((s,a,j)=>s|(1<<(2*j+a)),0);
 const cover=H.reduce((s,v)=>s|tag(v),0);
 if(cover!==63)continue;
 let direct=Infinity;for(let m=0;m<1<<H.length;m++){let r=0;H.forEach((v,i)=>{if(m>>i&1)r|=tag(v);});if(r===cover)direct=Math.min(direct,pop(m));}
 const signatures=new Set();
 for(let u of H)for(let v of H)signatures.add(u.reduce((s,x,j)=>s|(x===v[j]?(1<<(2*j+x)):0),0));
 let dp=Array(64).fill(Infinity);dp[0]=0;for(let s=0;s<64;s++)for(let sig of signatures)dp[s|sig]=Math.min(dp[s|sig],dp[s]+1);
 if(dp[63]!==direct)throw Error('cover identifications');
 instances++;largest=Math.max(largest,direct);
}
const E=[[0,0,0],[2,1,1],[3,2,2],[1,1,2],[2,2,0],[3,0,1]];
if(E.some((v,i)=>E.slice(i+1).some(u=>u.filter((x,j)=>x===v[j]).length>1)))throw Error('not linear');
let alternatives=[];
for(let m=0;m<64;m++)if(pop(m)===3){
 const A=E.filter((_,j)=>m>>j&1);
 if([0,1,2].every(j=>new Set(A.map(x=>x[j])).size===3))alternatives.push(m)
}
if(alternatives.join()!=='7,56')throw Error('extra slot matchings');
for(let d=1;d<=20;d++)for(let skip=0;skip<d;skip++){
 const used=Array.from({length:d-1},(_,i)=>i<skip?i:i+1);
 if(new Set(used).size!==d-1||used.includes(skip))throw Error('wrong unused incidence');
 gadgets++;
}
console.log({instances,largest,gadgets,alternatives});
~~~
