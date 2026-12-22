# A saturated C4 zero-sum XOR gate realizes arbitrary connected-set contact graphs

2026-12-22. Independently verified Hardy's 14-column counterexample, and amplify it from a disjoint product to an arbitrary graph compiler. In particular the published Conjecture 16 can fail maximally: for any prescribed equality exponent m>=2, every one of the 2^m-1 nonempty zero-sums can be minimal and PAIRWISE INTERSECT. The largest disjoint family is then one, rather than m. No priority claim against later literature.

## 1. Source and base gate

[Chang–Chen–Qu–Wang–Zhang, EJC 18 (2011), P133, p.8, Conjecture 16](https://www.combinatorics.org/ojs/index.php/eljc/article/download/v18i1p133/pdf/#page=8) predicts that if a finite abelian group has Davenport constant at least two larger than that of every quotient by an order-two subgroup, then an equality sequence with no zero term has exactly |S|-D(G)+1 disjoint minimal zero-sum subsequences. This is the published statement, paraphrased. The following uses indexed subsequences as in that paper.

Hardy's seed in C4^4, columns in the published Slack order:
```
1000,0100,0010,0110,1330,1330,0001,0001,3123,3123,1011,1011,2111,2111
```
The direct complete 16,384-subset replay gives masks 0,3854,12494,16320 (zero-based masks). The last equals XOR of first two nonzero masks. At 1-based positions 9 and 7 respectively, those masks read (1,0) and (0,1). At position 2 they both read 1. Thus each input pair (u,v) in F2^2 occurs exactly once in the seed's zero masks, and output bit at position2 equals u XOR v.

This proves Conjecture 16 false as written: D(C4^4)=13, quotient by any order-two subgroup has type C4^3 x C2 with Davenport constant11, no zero columns, length14, count4=2^(14-13+1), and three pairwise-intersecting minimal nonempty supports, not two disjoint. The p-group formula D=1+sum(n_i-1) follows either from the classical theorem or directly by the truncated augmentation ideal upper bound and basis repetitions for the lower bound. Every nonzero order-two vector in C4^d can be carried to 2e_1 by an invertible lift of a binary basis transformation, so D(C4^d/H)=3d-1, whereas D(C4^d)=3d+1. I searched for prior resolution using the published title, conjecture number and exact statement terms and found no earlier refutation in those results; that does not establish priority.

## 2. Grafting the XOR gate costs exactly 12 slots and 4 rank

Suppose an existing sequence in C4^d has zero-sum masks Z, and choose two distinct actual positions i,j, whose inclusion bits on Z are u,v. Add four new direct-product coordinates. In position i put the seed column 9 (3123) on these new coordinates; in j put seed column 7 (0001). On every other old position the new coordinates are zero. Append the other twelve seed columns, supported entirely in the new four coordinates, omitting exactly the two port columns.

A zero-sum subset of the enlarged sequence must restrict to an old zero-sum subset on the first d coordinates. Fix such a subset. Its two port bits select exactly one of the seed's four zero masks, so exactly one choice of the twelve new bits cancels the new coordinates. Conversely that choice yields a zero sum. Projection to the old positions is therefore a bijection of indexed zero masks, with the new physical position corresponding to seed position2 evaluating u XOR v. All new terms nonzero and all old remain nonzero. Length increases12, Davenport constant increases12, so equality N0=2^(|S|-D(G)+1) is preserved. This is a literal arithmetic XOR gate with unique auxiliary completion, not a modular rank assertion alone.

## 3. Arbitrary simple graph realization

Take any finite simple graph Q on m labelled vertices. Start with C4^m and four copies of each standard basis generator. Zero sums are the masks indexed by arbitrary vertex bits t in F2^m (each generator block selected whole or not). For every graph edge ij graft one XOR gate using one original basis-copy position for i and one for j. Repeated use of an old physical position is legal: add different direct-product coordinates each time; previous projection constraints are unchanged.

The group rank is d=m+4e(Q), sequence length 4m+12e(Q)=3d+m, and there are precisely 2^m zero masks. Each actual coordinate membership is zero, a vertex bit t_i, or an edge XOR t_i+t_j. Every vertex bit and every edge XOR occurs physically. D(C4^d)=3d+1, so count saturates the equality for every graph.

Identify a mask by its chosen vertex set U. We claim:

1. Its nonempty support is minimal iff Q[U] is connected. Indeed a support of a mask W lies inside the support of U iff W subset U and the set of graph edges crossing W is contained in the set crossing U. For nonempty proper W subset U, this is equivalent to having no edges between W and U minus W. (All other coordinate forms are repetitions or zero.) Thus a proper nonempty subsupport exists iff Q[U] is disconnected.
2. Two nonempty mask supports intersect iff U,V share a vertex OR some graph edge joins U to V. The case of disjoint sets is particularly transparent: the XOR coordinate of a crossing edge then appears in both, whereas no vertex bit appears in both.
3. The maximum pairwise-disjoint family of minimal zero sums is exactly alpha(Q): singleton atoms give an independent set; conversely choose a representative vertex from each of any disjoint supports, which by (2) are pairwise nonadjacent.

This realizes the entire connected-set contact geometry of any graph in equality sequences of a single type of finite abelian 2-group. Counts, labels, and intersections all follow from the exact XOR completion.

### Consequences

* Q=K_m: d=2m^2-m, length=6m^2-2m. For any m>=2 the number of minimal nonempty zero sums is 2^m-1 (the maximum possible), and EVERY pair intersects. Largest disjoint family is exactly one (the minimum possible). Thus the conjecture's predictions of m minimal atoms and disjointness both fail maximally at freely chosen m.
* Q=star on m vertices: d=5m-4, length=16m-12. There are 2^(m-1)+m-1 minimal supports, and maximum disjoint packing m-1. This gives exponentially many minimal zero sums even in ambient rank, using only linearly many gates.
* Q=path: minimal count m(m+1)/2 and packing ceil(m/2). Q=cycle (m>=3): minimal count m(m-1)+1 and packing floor(m/2). The connected-subset dictionary tracks the difference between a cycle and a star, rather than just exponent m. On Petersen or a hypothetical Moore graph use its actual connected-subset geometry; the zero-sum packing is the graph's independence number.
* Computational consequence: finding whether a sequence has at least k pairwise disjoint nonempty zero-sum subsequences is NP-hard EVEN when promised equality N0=2^(|S|-D+1) in C4^d. Reduction from Independent Set is the polynomial-size construction above. A certificate consists of disjoint indexed subsets and their modular sums, so the decision problem is in NP; requiring minimal supports does not change the optimum, because any nonempty zero-sum subset can be shrunk to a minimal one. This is a promised subclass hardness statement, not a claim that testing the equality promise itself lies in NP.

More generally the gate can build any desired linear coordinate form of the surviving F2^m mask code from its current physical forms, adding four rank and twelve columns each XOR without changing equality. Thus arbitrary binary linear code reads can be realized as a marked puncture of a saturated indexed zero-sum mask code. The extra auxiliary physical positions are explicit and are not silently identified away.

## Archive bridges
- [Parity circuits with actual XOR chain](https://github.com/eliottcassidy2000/math/commit/e12e162bb89d917e3657149f6c6cf7f3576db726): each input has a unique auxiliary assignment; here the gate is an actual extremal zero-sum sequence rather than a singular-series predicate.
- [Excluded totient absorbers compile Boolean relations](https://github.com/eliottcassidy2000/math/commit/4eb8a0f5eebe7d288535af8840ac92dea6210c88): valuation equalities turn support labels into literal Boolean projections. The present compiler uses modular equality and preserves the extremal count exactly.
- [Adaptive linked-deletion decoder and full-code examples](https://github.com/eliottcassidy2000/math/commit/b47b8c5f229163d8ab080744c20dca931f846e2d): marked coordinate forms determine actual codewords, not only their weights. The present graph construction supplies an explicit family of such physically named supports.

## Replay
First independently enumerate all seed subsets. The subsequent construction is certified by the induction in Section 2 (it would be inappropriate to try enumerating 2^368 subsets). For complete, path, star, cycle and empty graphs at m=2..8, the code checks every predicted zero mask by modular addition, all minimalities against connectedness, and all pair intersections against graph contact. Example K8 has rank120,length368,count256,minimal255,packing1. The eight-vertex star has rank36,length116,minimal135,packing7. The replay is not the upper-bound proof on the number of zero masks: uniqueness of each local auxiliary completion proves that exactly.
```js
const seed="1000,0100,0010,0110,1330,1330,0001,0001,3123,3123,1011,1011,2111,2111".split(",").map(w=>[...w].map(Number));
let masks=[];for(let v=0;v<(1<<14);v++){let u=[0,0,0,0];for(let j=0;j<14;j++)if(v>>j&1)for(let i=0;i<4;i++)u[i]=(u[i]+seed[j][i])%4;if(u.every(x=>!x))masks.push(v)}
if(masks.join()!=="0,3854,12494,16320")throw Error("seed");
let ports=[8,6],pattern=seed.map((_,i)=>((3854>>i)&1)+2*((12494>>i)&1));
if(pattern[ports[0]]!==1||pattern[ports[1]]!==2||pattern[1]!==3)throw Error("ports");
function build(m,E){
 let D=m,C=[],L=[];
 for(let i=0;i<m;i++)for(let t=0;t<4;t++){C.push([[i,1]]);L.push(1<<i)}
 function gate(a,b){let i=L.indexOf(a),j=L.indexOf(b);if(i<0||j<0||i===j)throw Error("input");
 let row=t=>seed[t].flatMap((v,k)=>v?[[D+k,v]]:[]);
 C[i].push(...row(ports[0]));C[j].push(...row(ports[1]));
 for(let t=0;t<14;t++)if(!ports.includes(t)){C.push(row(t));L.push((pattern[t]&1?a:0)^(pattern[t]&2?b:0))}
 D+=4;
 }
 for(let [i,j] of E)gate(1<<i,1<<j);
 if(D!==m+4*E.length||C.length!==3*D+m||C.some(r=>!r.length))throw Error("size");
 function parity(z){let p=0;while(z){z&=z-1;p^=1}return p}
 let W=[];for(let v=0;v<1<<m;v++){let S=Array(D).fill(0),mask=0n;for(let j=0;j<C.length;j++)if(parity(v&L[j])){mask|=1n<<BigInt(j);for(let [i,c] of C[j])S[i]=(S[i]+c)%4}if(S.some(Boolean))throw Error("sum");W.push(mask)}
 if(new Set(W).size!==W.length)throw Error("distinct");
 
 let adj=Array(m).fill(0);for(let [i,j] of E){adj[i]|=1<<j;adj[j]|=1<<i}
 function conn(v){let b=v&-v,old=0;while(b!==old){old=b;for(let i=0;i<m;i++)if(b>>i&1)b|=adj[i]&v}return b===v}
 let atoms=[];for(let a=1;a<W.length;a++){let min=true;for(let b=1;b<W.length;b++)if(a!==b&&(W[a]&W[b])===W[b]){min=false;break}if(min!==conn(a))throw Error("connected support");if(min)atoms.push(a)}
 for(let a of atoms)for(let b of atoms)if(a!==b){let joint=!!(a&b)||adj.some((r,i)=>(a>>i&1)&&(r&b));if(!!(W[a]&W[b])!==joint)throw Error("contact")}
 let independence=0;for(let v=0;v<1<<m;v++)if(!adj.some((r,i)=>(v>>i&1)&&(r&v))){let size=0;for(let b=v;b;b&=b-1)size++;independence=Math.max(independence,size)}
 return{m,edges:E.length,D:D,length:C.length,zeros:W.length,minimal:atoms.length,packing:independence};

}
let out=[];for(let m=2;m<=8;m++){let P=[];for(let i=0;i<m;i++)for(let j=i+1;j<m;j++)P.push([i,j]);for(let E of [P,P.filter(([i,j])=>j===i+1),P.filter(([i,j])=>i===0),P.filter(([i,j])=>j===i+1||(i===0&&j===m-1)),[]])out.push(build(m,E))}console.log(out);
```
