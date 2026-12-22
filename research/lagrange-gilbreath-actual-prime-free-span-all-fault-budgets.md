# Authenticated-span prime apex: complete fault-budget and bandwidth table for five and eleven gaps

**PROVED from actual prime witnesses and finite graph certificates.** [Hardy's seventeen-read result](https://github.com/eliottcassidy2000/math/blob/bcaa26a7bd5c8149b540f9ca824905b44741000b/research/hardy-gilbreath-eleven-gap-free-span-exact-17-bank.md) closes the one-lie eleven-gap exception in [Fermat's prism-bank theorem](https://github.com/eliottcassidy2000/math/blob/a1b72b5e719ab531e639ef21fc9b1084c4e2b3ab/research/fermat-gilbreath-actual-prime-eleven-gap-optimal-prism-bank.md). We extend this to every nonzero fault-distance requirement and to sharp physical maximum span with adjacent paid intervals allowed. The observed target is only the interior apex; the upper banks actually recover all heights. Ordered mod12 residues and exact first-to-last span are trusted and free. Every paid interval is a distinct named read, with arbitrary wrong integer answers and flagged erasures counted per read.

Let n=6 or12 prefix sites, t lies, e erasures, D=2t+e+1≥2. The optimal paid read count and simultaneous optimal maximum paid interval length are
```
2≤D≤n−2:  ceil((n−1)D/2) reads, length D−1.
D=n−1:     binom(n,2)−1 reads, length n−2.
D≥n:       impossible.
```
No assertion here for D=1 (zero faults), or for longer actual prime tapes.

For five gaps the read counts D=2,3,4,5 are 5,8,10,14. For eleven gaps D=2,...,11 they are 11,17,22,28,33,39,44,50,55,65. In particular one lie costs 8 or17, with maximum span **2** in both; one lie plus one erasure costs 10 or22, maximum span **3**. If paid intervals are restricted to lengths 2,3,4 (no adjacent lengths), the five-gap one-lie optimum is still 9, not 8; the eleven-gap cost 17 is Hardy's already verified restricted-bank result. These distinctions complement [Parmenides's no-free-span bandwidth tables](https://github.com/eliottcassidy2000/abstract-structures/blob/6b598d54277d2b8d5d7cacf54250a745d0d954c8/abstract-concepts/gilbreath-sharp-three-four-span-fault-banks.md).

## Prime lower bound

For every interior singleton, Fermat supplies opposite-apex actual consecutive windows differing only at that prefix site and retaining exact span; ordered mod12 residues also agree. Contract the two endpoints, because their relative difference is known. We independently found the same eleven-gap endpoint-pair witness as Hardy (starts 7719401 and 39341177) and the new five-gap counterpart:
```
2789: (1,3,2,1,8), apex5.
4493: (7,3,2,1,2), apex3.
```
Both prime spans 30, ordered residues mod12 agree; the interior positions are translated together relative to both endpoints. The two actual witnesses disagree on exactly the intervals incident to the contracted endpoint, with no disagreement on the span itself. All 376 integer positions across these four windows were checked by independent trial division.

Thus every one of the n−1 contracted vertices needs degree at least D: fewer differing reports can be hidden by erasing e and splitting at most 2t lies between the two opposite-apex transcripts. Summing degrees proves the first lower bound. The interior vertex 1 has at most B+1 distinct incident intervals of length at most B for B≤n−2; hence B≥D−1. At D=n−1 every interior vertex needs all of its n−1 physical incident edges, so every interval except the free span is forced; D≥n is impossible. This last step keeps the two endpoint contacts distinct even though their potentials are identified. For the restricted five-gap lengths 2,3,4 there are exactly nine eligible paid edges. None of the nine eight-edge subsets meets all five contracted degree bounds at D=3, and the original prism nine-edge bank remains valid.

## Attaining banks

For each finite n,D in the first range, build a graph on the original n physical sites excluding edge (0,n−1), with maximum edge length D−1. After contraction it has min cut D and ceil((n−1)D/2) edges. Explicit graphs below were obtained by an exact degree-target search, then checked independently on every contracted cut. This is a finite certificate rather than an unstated general graph existence theorem.

Subtract the authenticated span constant from any report incident to the last endpoint, giving the same difference read in the contracted graph. If two candidates disagree, the cut between one level set of their potential difference and its complement gives at least D mismatches. Consequently no two different potential vectors agree with the same corrupted transcript under the permitted budgets. Alternatively, D-edge connectivity provides D edge-disjoint paths from the contracted anchor to each site; after e erasures, at least 2t+1 paths survive, and at most t of their path sums are wrong. Their median recovers each height. At D=n−1 use all edges except the free span: a subset of k of the n−2 interior sites has k(n−k) crossing edges≥n−1, and length at most n−2.

The following lists are the exact certificates for all remaining ranges. Vertices numbered from zero.

```js
const banks=[{"n":6,"d":2,"bw":1,"E":[[0,1],[1,2],[2,3],[3,4],[4,5]]},{"n":6,"d":3,"bw":2,"E":[[0,1],[0,2],[1,2],[1,3],[2,4],[3,4],[3,5],[4,5]]},{"n":6,"d":4,"bw":3,"E":[[0,1],[1,2],[1,3],[1,4],[2,3],[2,4],[2,5],[3,4],[3,5],[4,5]]},{"n":12,"d":2,"bw":1,"E":[[0,1],[1,2],[2,3],[3,4],[4,5],[5,6],[6,7],[7,8],[8,9],[9,10],[10,11]]},{"n":12,"d":3,"bw":2,"E":[[0,1],[0,2],[1,2],[1,3],[2,3],[3,4],[4,5],[4,6],[5,6],[5,7],[6,8],[7,8],[7,9],[8,10],[9,10],[9,11],[10,11]]},{"n":12,"d":4,"bw":3,"E":[[0,1],[1,2],[1,3],[1,4],[2,3],[2,4],[2,5],[3,4],[3,5],[4,6],[5,6],[5,7],[6,7],[6,8],[7,9],[7,10],[8,9],[8,10],[8,11],[9,10],[9,11],[10,11]]},{"n":12,"d":5,"bw":4,"E":[[0,1],[0,2],[1,2],[1,3],[1,4],[1,5],[2,3],[2,4],[2,5],[3,4],[3,5],[3,6],[4,5],[4,6],[5,7],[6,8],[6,9],[6,10],[7,8],[7,9],[7,10],[7,11],[8,9],[8,10],[8,11],[9,10],[9,11],[10,11]]},{"n":12,"d":6,"bw":5,"E":[[0,1],[1,2],[1,3],[1,4],[1,5],[1,6],[2,3],[2,4],[2,5],[2,6],[2,7],[3,4],[3,5],[3,6],[3,7],[4,5],[4,8],[4,9],[5,8],[5,10],[6,9],[6,10],[6,11],[7,8],[7,9],[7,10],[7,11],[8,9],[8,10],[8,11],[9,10],[9,11],[10,11]]},{"n":12,"d":7,"bw":6,"E":[[0,1],[0,2],[1,2],[1,3],[1,4],[1,5],[1,6],[1,7],[2,3],[2,4],[2,5],[2,6],[2,7],[3,4],[3,5],[3,6],[3,7],[3,8],[4,5],[4,8],[4,9],[4,10],[5,9],[5,10],[5,11],[6,8],[6,9],[6,10],[6,11],[7,8],[7,9],[7,10],[7,11],[8,9],[8,10],[8,11],[9,10],[9,11],[10,11]]},{"n":12,"d":8,"bw":7,"E":[[0,1],[1,2],[1,3],[1,4],[1,5],[1,6],[1,7],[1,8],[2,3],[2,4],[2,5],[2,6],[2,7],[2,8],[2,9],[3,4],[3,5],[3,6],[3,7],[3,8],[3,10],[4,5],[4,6],[4,9],[4,10],[4,11],[5,7],[5,9],[5,10],[5,11],[6,8],[6,9],[6,10],[6,11],[7,8],[7,9],[7,10],[7,11],[8,9],[8,10],[8,11],[9,10],[9,11],[10,11]]},{"n":12,"d":9,"bw":8,"E":[[0,1],[0,2],[1,2],[1,3],[1,4],[1,5],[1,6],[1,7],[1,8],[1,9],[2,3],[2,4],[2,5],[2,6],[2,7],[2,8],[2,10],[3,4],[3,5],[3,6],[3,7],[3,9],[3,10],[3,11],[4,5],[4,6],[4,8],[4,9],[4,10],[4,11],[5,7],[5,8],[5,9],[5,10],[5,11],[6,7],[6,8],[6,9],[6,10],[6,11],[7,8],[7,9],[7,10],[7,11],[8,9],[8,10],[8,11],[9,10],[9,11],[10,11]]},{"n":12,"d":10,"bw":9,"E":[[0,1],[1,2],[1,3],[1,4],[1,5],[1,6],[1,7],[1,8],[1,9],[1,10],[2,3],[2,4],[2,5],[2,6],[2,7],[2,8],[2,9],[2,10],[2,11],[3,4],[3,5],[3,6],[3,7],[3,8],[3,9],[3,10],[3,11],[4,5],[4,6],[4,7],[4,8],[4,9],[4,10],[4,11],[5,6],[5,7],[5,8],[5,9],[5,10],[5,11],[6,7],[6,8],[6,9],[6,10],[6,11],[7,8],[7,9],[7,10],[7,11],[8,9],[8,10],[8,11],[9,10],[9,11],[10,11]]}];
function ck({n,d,bw,E}){
 if(E.length!==Math.ceil((n-1)*d/2)||Math.max(...E.map(([i,j])=>j-i))!==bw||bw!==d-1)throw Error("cost");
 if(E.some(([i,j])=>i===0&&j===n-1)||new Set(E.map(e=>e.join())).size!==E.length)throw Error("physical names");
 let min=Infinity;
 for(let s=1;s<1<<(n-2);s++){let f=i=>i===0||i===n-1?0:((s>>(i-1))&1);let c=E.filter(([i,j])=>f(i)!==f(j)).length;min=Math.min(c,min);}
 if(min!==d)throw Error("cut");
}
for(let B of banks)ck(B);
const all=[];for(let i=0;i<6;i++)for(let j=i+2;j<6&&j-i<=4;j++)all.push([i,j]);
if(all.length!==9)throw Error("restricted inventory");
for(let q=0;q<all.length;q++){let deg=Array(6).fill(0);for(let j=0;j<all.length;j++)if(j!==q){let [u,v]=all[j];deg[u]++;deg[v]++}if(deg[0]+deg[5]>=3&&deg.slice(1,-1).every(x=>x>=3))throw Error("eight possible");}
const W=[{"starts":[2789,4493],"tapes":[[1,3,2,1,8],[7,3,2,1,2]],"apices":[5,3],"span":30},{"starts":[7719401,39341177],"tapes":[[3,6,4,8,4,3,8,7,5,7,23],[15,6,4,8,4,3,8,7,5,7,11]],"apices":[7,1],"span":156}];
function prime(n){if(n<2)return false;for(let d=2;d*d<=n;d++)if(n%d===0)return false;return true;}
function apex(g){while(g.length>1)g=g.slice(1).map((v,i)=>Math.abs(v-g[i]));return g[0];}
for(let w of W){let P=w.tapes.map((g,k)=>{let a=[w.starts[k]];for(let v of g)a.push(a.at(-1)+2*v);for(let x=a[0];x<=a.at(-1);x++)if(prime(x)!==a.includes(x))throw Error("adjacency");if(a.at(-1)-a[0]!==w.span||apex(g)!==w.apices[k])throw Error("metadata");return a});
 let n=P[0].length;if(P[0].some((v,i)=>v%12!==P[1][i]%12)||w.apices[0]===w.apices[1])throw Error("residue");
 for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)if((P[0][j]-P[0][i]!==P[1][j]-P[1][i])!==((i===0||i===n-1)!==(j===0||j===n-1)))throw Error("boundary");
}
```

## Three archive transfers

- [October fivefold boundary, retained geometry and graph guards](https://github.com/eliottcassidy2000/math/blob/dba52210f48b7f0c4d85c6029a4b635ee8533ef5/05-knowledge/results/fivefold_boundary_20261018g.md) distinguishes contraction preserving circulation from Schur reduction preserving energy. Here contraction is exact because a potential difference is authenticated, not because every physical quantity is preserved.
- [December Petersen/Kuratowski support choices](https://github.com/eliottcassidy2000/math/blob/dba52210f48b7f0c4d85c6029a4b635ee8533ef5/05-knowledge/results/prime_cycle_surfaces_20261207/SUPPORTS.md) retains two-site supports before quotienting. This is essential at maximal fault distance, where the two physical endpoint edges are differently named even after identifying their anchor potentials.
- [Marked Kneser tree law](https://github.com/eliottcassidy2000/math/blob/dba52210f48b7f0c4d85c6029a4b635ee8533ef5/05-knowledge/results/riemann_kneser_carrier_marked_tree_and_full_smith_20261212.md) retains the physical omitted-neighbor color on contracted edges; it suggests tracking span (edge length) separately from the contracted graph's cut count. The sharp bandwidth saving D→D−1 is precisely an effect of authenticated endpoint identification.

Scope: exact interior apex observers on actual prime tapes of the two stated lengths under global report faults. This does not estimate the cost of acquiring the trusted residues or free span, and does not prove a leading-wall recurrence.
