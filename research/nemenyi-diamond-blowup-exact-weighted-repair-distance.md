# Exact weighted blow-up distance for diamond reconstruction

2026-12-23. A local-test obstruction can be made dense while preserving every six-vertex card and every bipartite pair-link. This is a theorem about reconstruction of tournament diamond hypergraphs, not an Erdős #151 counterexample.

For a tournament T write D(T) for its 4-uniform hypergraph of induced diamonds (a directed triangle with a source or sink). For any 4-graph H on [r] and positive integral multiplicities m_i let H(m) be its transversal blow-up: each marked base quartet lifts to all choices of one vertex from each of its four distinct parts, and no nontransversal quartet is marked.

**Theorem.** The minimum symmetric-difference edit distance of H(m) to a tournament diamond hypergraph is exactly

    min_T sum_{Q in D(T) symmetric difference H} product_{i in Q} m_i,

where the minimum on the right is over tournaments on [r]. This holds with arbitrary unequal positive multiplicities.

Proof: for any candidate tournament S on the expanded vertices, choose one uniform independent representative from every part. The induced tournament S' on those representatives has weighted discrepancy at least the displayed minimum. Its expected weighted discrepancy is exactly the number of incorrectly marked *transversal* quartets of S: each possible quartet has selection probability the reciprocal of its product weight. The total discrepancy also includes any nontransversal errors, proving the lower bound. Conversely take an optimizing base tournament and replace every vertex by a transitive module, with coherent arcs between modules. A quartet containing two vertices from the same module has either zero directed triangles or two (if the two other vertices form a cyclic triple of modules with it); it never has exactly one. The cases three or four vertices in a module and two pairs from two modules are transitive. Thus every nontransversal quartet is unmarked, and transversal marks are precisely the base marks. This attains the lower bound.

## A seven-site witness and exact distance

Use H with the ten quartets
```
0126 0156 0246 1236
0135 0145 0234 0245 1234 1235
```
Each 5-set has 0 or 2 marks (six have 0 and fifteen have 2); each pair-link is bipartite. It is not realizable. Switch vertex 6 to a source (switching a single vertex toggles cyclicity on d(3−d) mixed triples inside a given four-vertex set, an even number, so diamond parity is unchanged). Write x_ij∈{+,-}, i<j<6. Required root triangles impose x_ab=x_bc=−x_ac. Set x01=+ by global converse. Cycles 012,015,024,123 force x12=x15=x04=x23=+, and x02=x05=x24=x13=−. Unmarked 045 forces x45=−, unmarked 145 forces x14=+, unmarked 234 forces x34=−, making 134 cyclic, a contradiction.

The distance is exactly four. On every set of five vertices any tournament diamond hypergraph has even mark count: a diamond indicator is the parity of cyclic triples in its quartet, and each triple occurs twice in a five-set. The same parity holds for H. Their nonempty symmetric difference is therefore even on each five-set. For any marked difference quartet Q, each outside vertex forces at least one other marked difference quartet in the corresponding five-set; those three other marks are distinct. So discrepancy has size at least 4. For the matching upper, use root 6 as source and the six-vertex tournament bit mask 556 in lexicographic edge order (bit 1 means first vertex beats second). Its four disagreements are 0126,0136,0146,0156. In particular no computation of a large expanded tournament is required.

Every six-vertex restriction of H is realizable. The six masks below give correction stars, each sharing the displayed common triple, whose union of common triples covers [7]. On deleting any vertex use a row whose shared triple contains that vertex.

| Mask | Four discrepancies | Common triple |
|---:|---|---|
|556|0126 0136 0146 0156|016|
|557|0125 0135 0145 0156|015|
|973|0126 1236 1246 1256|126|
|1005|0123 1234 1235 1236|123|
|5340|0126 0236 0246 0256|026|
|5342|0124 0234 0245 0246|024|

The pair-link bipartition masks in lexicographic pair order are:
```
36 18 6 6 6 18 9 5 5 5 9 3 3 3 9 3 2 2 1 1 1
```
Here the bit at a vertex gives its bipartition class.

## Dense all-scale obstruction

For arbitrary clone sizes all five-cards still have zero or two marks: if all five labels are distinct this is inherited; four distinct labels give two identical possible transversal marks; three or fewer give none. Each distinct-part pair-link is a blow-up of the original bipartite graph with isolated vertices added; a same-part pair-link is empty. Every six-vertex induced subhypergraph has at most six original labels and is realizable by the appropriate transitive module construction. Exactly the seven-vertex transversals are nonrealizable (all other seven-sets have at most six original labels).

In particular for equal sizes m, there are 7m vertices, exactly m^7 nonrealizable seven-cards and an exact global edit distance **4m^4**. As m→∞ the relative edit distance tends to 96/2401≈0.0399833, and the proportion of nonrealizable seven-cards tends to 7!/7^7≈0.0061199. Thus even perfect local verification at six sites plus arbitrary-size pair-link bipartiteness is compatible with a positive, explicitly computable fraction of incorrect global quartet data.

## Small certificate

```js
const C=(n,k)=>{let R=[];function f(L,j){if(L.length===k){R.push(L);return}for(let i=j;i<n;i++)f([...L,i],i+1)}f([],0);return R};
const E=C(6,2), Q=C(7,4), H=new Set("0126 0156 0246 1236 0135 0145 0234 0245 1234 1235".split(" "));
const bit=(s,a,b)=>s>>E.findIndex(e=>e[0]===a&&e[1]===b)&1;
function cyc(s,[a,b,c]){if(c===6)return 0;return +(bit(s,a,b)===bit(s,b,c)&&bit(s,a,b)!==bit(s,a,c));}
function diff(s){return Q.filter(q=>{let k=0;for(let j=0;j<4;j++)k^=cyc(s,q.filter((_,i)=>i!==j));return k!==+H.has(q.join(""));}).map(q=>q.join(""))}
for(let q of C(7,5)){let n=Q.filter(a=>a.every(i=>q.includes(i))&&H.has(a.join(""))).length;if(n!==0&&n!==2)throw Error("five-card");}
let B=[36,18,6,6,6,18,9,5,5,5,9,3,3,3,9,3,2,2,1,1,1];
C(7,2).forEach(([u,v],j)=>{Q.filter(q=>q.includes(u)&&q.includes(v)&&H.has(q.join(""))).forEach(q=>{let [a,b]=q.filter(x=>x!==u&&x!==v);if(!((B[j]>>a^B[j]>>b)&1))throw Error("link");})});
for(let [s,t] of [[556,"016"],[557,"015"],[973,"126"],[1005,"123"],[5340,"026"],[5342,"024"]]){let d=diff(s);if(d.length!==4||!d.every(q=>[...t].every(v=>q.includes(v))))throw Error("distance witness");}
```

Historical connections: [Session197 clone matching and finite-seed obstruction](https://github.com/eliottcassidy2000/math/blob/de5312d4f541737dfe4fcc5e6e29340e22437a3a/session197/ribbon-clone-matching/PROOF.md) uses the same precisely transitive clone carrier; [THM-2795 tree-star circuit and V4 diamonds](https://github.com/eliottcassidy2000/math/blob/de5312d4f541737dfe4fcc5e6e29340e22437a3a/01-canon/theorems/THM-2795-tree-star-circuit-dwell-time-v4-diamonds-and-ternary-move-boundary.md) separates local affine moves and global connectivity; [October classification provenance for near-critical tournaments](https://github.com/eliottcassidy2000/math/blob/de5312d4f541737dfe4fcc5e6e29340e22437a3a/05-knowledge/results/session102_tournament_classification_20261029/history/PROVENANCE_AND_TARGETS.md) distinguishes the behavior of marked deletion types. The new weighted edit identity follows from the transversal averaging proof alone.
