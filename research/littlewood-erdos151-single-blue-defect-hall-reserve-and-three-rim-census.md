# Erdős #151 at a Ramsey jump: one blue defect forces a three-class Hall reserve

**Direct safe-set reduction and exact local census; no full proof.** This follows the [root-multiplicity repair price](https://github.com/eliottcassidy2000/math/blob/d34b3b3fa126aa18bb76ab6079a724282b8ae2e8/research/heraclitus-erdos151-defect-root-multiplicity-cycle-code-adic-plateau.md) beyond its deletion-slack route. Assume a K4-free graph G has a palette with exactly one monochromatic triangle, say the blue C={a,b,c} after a color swap. Make all edges outside triangles red. Write k=H(n). If G is a counterexample to #151, the red graph R is triangle-free, alpha(R)=k, and EVERY maximum independent set I contains C: otherwise it already avoids every maximal clique of G. If alpha(R)>k, one can omit one site of C and still have size k, so equality is forced.

Fix any such I. For each C-edge ij let X_ij be the set of common RED neighbors of its endpoints, outside I. Each class is nonempty; otherwise adding the edge ij to R creates no triangle and produces a full clique-edge certificate. The three classes are disjoint (no K4). Two witnesses in one class cannot be adjacent in G, since both join the same edge ij of C. Different classes share a C endpoint, hence an edge between them must be blue and nonfree. A triangle of witnesses would necessarily be blue, contradicting uniqueness of C. Thus the full witness graph is triangle-free as an ordinary graph, not just as a red subgraph.

For any selected subset Y of the witness family, put D=N_G(Y) intersect (I minus C). This is the set of ACTUAL exterior contacts, not just red contacts.

## Hall constraints without deleting a vertex of the host

1. If Y meets at most two classes, choose a C vertex incident to both corresponding pair labels (one endpoint if just one class). Remove this one C vertex and D from I; insert Y. Each inserted vertex sees at most one retained C vertex; edges across its witness classes see different retained C vertices. All edges of Y and its retained C contacts are nonfree, and no triangle containing a newly inserted vertex remains. The old C is broken. This is a safe set of size k-1-|D|+|Y|. Failure therefore implies |Y|<=|D|: **every two of the three classes have a joint matching into their exterior contacts**.
2. For arbitrary Y, remove all three C sites and D and insert Y. The same absence of triangles and free edges proves a safe set of size k-3-|D|+|Y|. Hence failure implies |Y|<=|D|+2. The transversal matroid of the full witness family has nullity at most two.
3. If some pair of witness classes has NO edges between them on Y, retain the shared C vertex of those two labels and delete the other two C sites. No triangle involving the retained C vertex and Y exists. Now failure gives |Y|<=|D|+1.

In particular a deficiency-two subfamily must use at least two witnesses of each of the three pair types (otherwise deleting that entire type contradicts (1)), hence at least six witnesses, and the three-class quotient must have all three cross-edge types, even though the witness graph itself is triangle-free. If the full witness family misses one cross-edge type, its total matroid nullity is at most one and any deficient circuit is unique and has all three types. For a matroid, two distinct circuits in a nullity-one ground set are impossible by rank submodularity and independence of their intersection.

Since |D|<=k-3, a one-defect host is confirmed whenever the total number of pair witnesses is at least k, or at least k-1 with a missing cross-edge type. At k=10, ten pair witnesses close the actual safe-set problem, not just the palette. For maximum degree nine, the largest possible sum of pair witnesses is ten (each C vertex has two C neighbors and counts the two incident witness classes); the only counts giving ten are permutations of (4,3,3). This is the same numerical profile as the recent leaf-page refund discussion, but here it is a direct safe-set exchange even though one selector defect remains.

## Three-witness minimal Hall circuit: exact 8-site obstruction census

The smallest deficient subset has one witness of each pair type, and two exterior contacts p,q: all three supports nonempty, every two supports have union {p,q}, and all three also have union {p,q}. Label C=0,1,2; p,q=3,4; the witnesses 5=(01),6=(02),7=(12). Enumerate all three by two contacts as absent/red/blue, all remaining I-edges as absent/blue, and witness-witness edges as absent/blue. Require K4-freeness and exactly the one blue triangle C in this restriction. No other edges are possible. For a possible actual free-edge set take any subset of locally unsupported red edges, since every blue edge is nonfree globally and every locally triangle-supported edge is nonfree. A 5-set avoiding the local maximal triangles and actual free edges replaces the five named sites in I; no inserted witness has any additional contact to the rest of I by the definition of D.

There are 27,607 legal local graphs; just 43 still fail the safe swap when every possibly free edge is made free. Testing every subset of those possible free edges leaves 79 failing marked graphs: **60 with four actually free edges, 18 with five, one with six**. Every failing graph needs a free witness contact in EACH exterior column and at least four in total. No failing graph has more than one blue cross-witness edge. Thus the smallest deficient three-type circuit is eliminated in any host chart where either exterior contact is entirely nonfree to these witnesses, or their total free contacts are at most three. This is a finite exact local statement, with conservative ambient free-edge flags, not a claim that a surviving local chart extends to a global counterexample.

The four minimum-free-contact records include one with no witness-witness edges, all four witness-exterior contacts red and free, support multiset {1,2,3}. This shows why insisting on a matching into the two exterior names is genuinely too strong, even though no such eight-vertex object is a counterexample to #151 itself.

## Three prior mechanisms

- [BSD three-shore octahedral repair](euler-bsd-rainbow-triangle-octahedron-distance.md): the rainbow triple of witnesses over the three pair labels would make the missing octahedral face, but that face would itself be a second blue defect. Here it is forbidden by the actual palette, not by an assumed geometric embedding.
- [Moore double-star projected circuit](nemenyi-moore-double-star-projected-circuit.md): retaining a rank-one loss rather than counting all local collisions; the present rank is the transversal matroid rank, and deleting one C site rather than two is what prices one circuit.
- [Erdős 19 round-robin hinge petals](../weil_erdos19_round_robin_hinge_petals_20261211.md): exact physical availability lists and the Hall deficit with one spare resource. Here the spare resource is the second deleted C site, and two-shore matches are exact.

The [older marked-link bicircular atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/37059f8e416b0234901db6d037895452c10c5b9f/concepts/marked-link-extension/bicircular-rank-and-clique-marks.md) warns that pairwise shared parents do not rule out a rainbow clique. The single blue defect rules that particular triangle out automatically, but retaining a C vertex still requires the corresponding cross-witness class pair to be edgeless. The next test is the six-witness deficiency-two chart and the possible free-contact cost there.

## Exact replay
```js

const N=8,V=(1<<N)-1,a=[0,1,2],w=[3,4],X=[5,6,7],P=[[0,1],[0,2],[1,2]];
const pair=[];for(let i=0;i<N;i++)for(let j=i+1;j<N;j++)pair.push([i,j]);
const bit=(i,j)=>1<<pair.findIndex(([u,v])=>u===Math.min(i,j)&&v===Math.max(i,j));
const red0=P.reduce((r,p,k)=>r|bit(p[0],X[k])|bit(p[1],X[k]),0),blue0=bit(0,1)|bit(0,2)|bit(1,2);
const Iedge=[];for(let i=0;i<5;i++)for(let j=i+1;j<5;j++)if(j>=3)Iedge.push(bit(i,j));
const Xedge=[bit(5,6),bit(5,7),bit(6,7)],E=X.flatMap(x=>w.map(y=>bit(x,y)));
const tris=[],fours=[],sets=[];
for(let s=0;s<=V;s++){let b=[];for(let i=0;i<N;i++)if(s>>i&1)b.push(i);let p=0;for(let i=0;i<b.length;i++)for(let j=i+1;j<b.length;j++)p|=bit(b[i],b[j]);if(b.length===3)tris.push([s,p]);if(b.length===4)fours.push(p);if(b.length===5)sets.push([s,p]);}
let valid=0,bad=0,examples=[],types={},realBad=0,realCounts={},noFreeColumn=0,byType={};
for(let c=0;c<729;c++){
 let d=c,R=red0,B0=blue0,S=[];for(let i=0;i<3;i++){let s=0;for(let j=0;j<2;j++){let q=d%3;d=d/3|0;if(q){s|=1<<j;if(q===1)R|=E[2*i+j];else B0|=E[2*i+j]}}S.push(s)}
 if(S.some(s=>!s)||S.reduce((a,b)=>a|b,0)!==3||S.some((s,i)=>S.some((t,j)=>j>i&&(s|t)!==3)))continue;
 for(let i=0;i<128;i++){let B1=B0;Iedge.forEach((p,k)=>{if(i>>k&1)B1|=p});
 for(let j=0;j<8;j++){let B=B1;Xedge.forEach((p,k)=>{if(j>>k&1)B|=p});
 let G=R|B;if(fours.some(p=>(p&G)===p))continue;
 let T=tris.filter(([s,p])=>(p&G)===p);if(T.some(([s,p])=>s!==7&&((p&R)===0||(p&B)===0)))continue;
 let covered=T.reduce((r,[s,p])=>r|p,0),F=R&~covered;
 valid++;
 let good=sets.some(([s,p])=>!(p&F)&&T.every(([u])=>(u&s)!==u));
 if(!good){bad++;for(let f=F;;f=(f-1)&F){if(!sets.some(([s,p])=>!(p&f)&&T.every(([u])=>(u&s)!==u))){realBad++;let fc=0;for(let t=f;t;t&=t-1)fc++;realCounts[fc]=(realCounts[fc]??0)+1;if(w.some(z=>!X.some(x=>f&bit(x,z))))noFreeColumn++;let key=S.slice().sort().join("");byType[key]??={};byType[key][fc]=(byType[key][fc]??0)+1;}if(!f)break;}let key=S.slice().sort().join('');types[key]=(types[key]??0)+1;if(examples.length<5)examples.push({S,R:pair.filter(([a,b])=>R&bit(a,b)),B:pair.filter(([a,b])=>B&bit(a,b)),F:pair.filter(([a,b])=>F&bit(a,b))})}
 }}
}
if(valid!==27607||bad!==43||realBad!==79||realCounts[4]!==60||realCounts[5]!==18||realCounts[6]!==1||noFreeColumn!==0)throw Error('census');
console.log({valid,bad,types,realBad,realCounts,noFreeColumn,byType});

```
