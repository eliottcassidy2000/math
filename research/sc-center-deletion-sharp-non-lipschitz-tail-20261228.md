# Sharp first non-Lipschitz tail for the self-converse center-deletion map

**PROVED sharp asymptotic** using finite rank-six core census and conditional exterior rigidity. For a uniformly chosen odd SC class T on 2m+1 vertices, let E be the property that some ordinary blue edge T→U has canonical center-deletion images at ordinary distance >1. The cards are self-converse, so their distance is unchanged by converse folding. Then in both the uniform fixed-involution chart and the uniform ordinary SC class law,

    Pr(E) = 294912 binom(m,4) 2^(−6m)
             + O(m³ 2^(−6m)) + O(poly(m) 2^(−(6+ε)m))

for some ε>0. In particular Θ(m⁴2^(−6m)). The earlier [rank-two simple-degree law](https://github.com/eliottcassidy2000/math/commit/5b559b452875cc901b079bb9a98be6525a609754) and [exact linear-distortion carousel](https://github.com/eliottcassidy2000/math/commit/699d793fa51c24a5efe68155675d4a37a7176516) concerned different typical/worst-case observables. This theorem identifies the first atypical support.

## 1. Alternating path and cycle ranks

Fix a reversing involution J of T. For a blue flip to U choose a reversing involution K of U. Put R=KJ, so the original T has at most two ordinary arc disagreements under R. If K fixes the changed arc or already reverses T, one may choose the same K-center for both endpoints and their deletion distance is at most1. Otherwise K-reversal fails at exactly the two arc positions e,Ke, where e is the physical flip.

If the two centers differ, their joint matching graph consists of an alternating path of length 2l between the centers, possible disjoint alternating even cycles of lengths ≥4, and common matching edges. On the path R has one cycle of length 2l+1 (permutation defect 2l); on an alternating cycle of length2a it has two a-cycles (defect2a−2). Thus its total permutation defect r is even, and its orbit partition is J-invariant since JRJ=R^−1. On the center path a power R^(−l) aligns centers; applying it to T costs at most2l arc discrepancies and adding the flip at most one, so image distance ≤2l+1. No need to choose the specific path orientation beyond choosing the shorter power.

For a fixed support S with r defect, every common outside mirror pair gives |S| independent chart bits to its chosen endpoint. Exact outside comparison says the row is constant on R cycles, costing r bits. If it is not constant the Hamming difference along R is an even positive number (binary row permuted); reading both outside endpoints doubles it, costing ≥4 total arc errors. Since the entire allowed discrepancy is only2, every exterior row is EXACTLY constant. With p original moved mirror pairs (and the center), exterior probability is 2^(−r(m−p)).

The near-permutation estimate in the [rank-two proof](https://github.com/eliottcassidy2000/math/commit/5b559b452875cc901b079bb9a98be6525a609754) applies at every fixed higher rank: small support costs r(m−O(r)) bits and large support has Ω(n²) affine comparison rank, even after discarding O(1) errors. In particular r≥8 events have O(poly(m)2^(−8m)) probability. For weighted expectations involving an additional exact centralizer element h, apply the same outside row argument to the union partition of R and h, whose rank is at least r; a union support of two small-support permutations still has k≤2rank, while a large one contributes Ω(n²) constraints from its own comparisons. The sum of probabilities (not merely a union probability) obeys the corresponding fixed-rank bound.

## 2. Rank at most four is always Lipschitz

r=0: centers identical or same K-reversal on both, distance≤1.

r=2 moving center: one triple (center+pair); exterior uniform as above, so triple is a module. The internal flip changes only a two-vertex deletion card, which has a single tournament class; else K already reverses parent. Distance≤1 (indeed 0 for the internal changed-center case).

r=4 moving center options:
- one five-site path, no other component: uniform exterior, deletion cards are even SC tournaments of order4. There are two such classes, transitive and strong, adjacent by flipping the extreme arc of the transitive tournament. Hence distance≤1.
- three-site path plus four-site alternating cycle: the latter's R restriction is a nontrivial double transposition, which cannot be an ordinary automorphism of any tournament (it swaps the endpoints of an arc). Therefore at least two K-reversal mismatches occur internally there: the mismatch set for an involution is a union of two-element edge-position orbits, with no mismatch on a fixed mirror edge. These spend the entire budget. The triple is exactly K-reversing internally. Its cross rows to the alternating cycle are exact R-invariants; orbit lengths3 and2 are coprime, so all triple vertices have identical orientations to each individual site of the other component. Together with uniform exterior rows this makes the triple a module. Replace J by K on that triple alone to obtain a reversing involution of the ORIGINAL board with the child's center. Thus deleting that same center gives distance≤1.

Exactly the same reasoning disposes of a rank-six five-site path plus alternating four-cycle (coprime lengths5,2). Rank-six three-site path plus two alternating four-cycles is impossible since each four-cycle requires ≥2 mismatches internally. Rank-six path7 uses only three original pairs, hence contributes O(m³2^(−6m)). The only leading support type is a center triple plus alternating six-cycle, using four pairs plus center (9 sites).

## 3. Dominant core, colored read and exact finite ledger

Choose four of the m original mirror pairs. An R-cycle partition of dominant type has one J-invariant triple (center and one of these pairs) and two exchanged triples, each selecting one vertex per remaining pair. Number of partitions per chosen support: 4·2³/2=16. For each partition, orient R as a 3-cycle on the center triple in either direction and another 3-cycle on one exchanged triple in either direction; on the other triple JRJ=R^−1 forces orientation. This gives exactly four K=RJ involutions of the required type.

The representative used in the replay has

    J=(01)(34)(56)(78), center2,
    groups {0,1,2}, {3,5,7}, {4,6,8}.
    K options:
    [2,1,0,8,5,4,7,6,3],
    [2,1,0,6,7,8,3,4,5],
    [0,2,1,8,5,4,7,6,3],
    [0,2,1,6,7,8,3,4,5].

A 9-site J-chart has 20 independent bits. For each of its 2^20 internal orientations test all four K's. If K fails at two arcs, either repair produces a blue physical mark; compare center-deleted cores by the minimum over permutations preserving the three R-block colors. Count a parent mask once if some such repair has colored distance>1. Literal replay gives **1152 masks**, all with |Aut(core)∩C(J)|=1 on the color-preserving relabelings (enumerate six permutations of one exchanged triple, extend via J; center transposition forbidden by odd ordinary automorphism order). This is the union of successful parent masks, NOT a sum of child repair counts.

There are actual arbitrary-order witnesses, not just a formal core ledger. For example raw lex pair mask26259791305, flip (5,8), with fixed J above and K=(12)(38)(45)(67), gives the following card score groups:

    (3,4) | (2,2,4) | (3,5,5)
    (3,4) | (3,3,3) | (4,4,4).

Outside R-constant rows occur with probability 2^(−6(m−4)). The scores of exterior vertices are identical in the two deletion images (both omitted centers are in the same center triple). The core score shifts after subtracting common m−4 are 0,S,−S, where S is the sum of differences of the two independent exchanged-triple row bits at each outside pair, symmetric about zero. The sorted-score L¹ difference is ≥4 for every integer S except 1 (when it is 2). Adding identical exterior scores cannot alter this L¹ distance: it equals the sum of absolute differences of cumulative integer score counts. Thus at least half of exterior charts for this core have ambient distance>1. The following conditional argument gives the full coefficient, including cases where scores alone are insufficient.

## 4. Conditional exterior rigidity

Conditional on the dominant R-partition and its exact outside row constraints, the exterior-even tournament is a uniform SC chart. For each exterior mirror pair there are three independent row bits, one per core color toward its first endpoint; the other endpoint is determined by J. These bits are independent of the exterior-even chart. Fix any internal T and repair U in the finite core bank.

We claim with conditional probability 1−O(poly(m)2^(−εm)) every card relabeling with at most one mismatch fixes the exterior vertices pointwise and preserves the three colors. Extend a candidate card relabeling g to the whole vertex set by mapping the deleted parent center to the deleted child center (both in the center triple). Only comparisons incident to the parent or child omitted center, or otherwise involving the fixed nine-site core, need special treatment.

If g moves a positive number s of exterior vertices and small support, use untouched exterior J-pairs. Comparing arcs from each moved exterior vertex to one endpoint of an untouched pair joins independent row variables: an exterior vertex has its own chart bit for that endpoint, distinct from the three core color variables and from every other exterior vertex bit. Even when its target lies in the core, the source bit is distinct. The graph of these constraints has at least s distinct nonisolated source variables, so costs ≥s/2 independent binary equalities per untouched pair. If counting J-saturated support, at least half the moved exterior positions are actual g-support; use the weaker s/4 bound. At most one faulty pair can be ignored. The number of candidate maps with s exterior touches is at most n^{O(s+9)}; for small support the untouched pair count is ≥c m. Summing over s≥1 is O(poly(m)2^(−εm)) for some ε>0.

For macroscopic support there are Ω(n²) comparisons between exterior physical arc positions sent to other exterior positions, discarding the O(n) comparisons incident to the core or its images. At most two exterior vertices can satisfy g(i)=J(i), else pairs between three of them incur three discrepancies; these pairs are wholly exterior and hence not omitted. The large-support bounded-degree affine constraint graph argument in the rank-two proof applies to the independent exterior-even chart unchanged. The n! union bound is negligible.

If g fixes exterior pointwise but crosses core colors, some undeleted vertex travels to a different color (the deleted-center mapping itself stays in the center triple), and matching its row imposes at least one independent comparison on every exterior pair except at most one. Since colors have independent first-endpoint variables, this again costs 2^(−m+O(1)). Only finitely many core permutations need checking. These three cases prove the claim. Conversely every color-preserving core relabeling extended by exterior identity has exactly the core's mismatch cost, because the exterior rows depend ONLY on color.

The same conditional estimates bound the **expected number** of nonlocal ordinary automorphisms commuting with J, since the above union bounds sum over all candidate maps (strengthening the probability bound). A local ordinary automorphism preserving colors has bounded order, with centralizer precisely the finite count in §3. Thus the class-weighted contribution of each successful internal core agrees with its local centralizer weight1, with exponentially small relative error. Other internal masks can become successful only on the same rare nonlocal comparison error (in fact the local colored upper bound always lifts). These statements hold uniformly since the internal bank is finite.

## 5. Counting and error

For each choice of four mirror pairs and each of its 16 partitions, probability of exterior alignment is 2^(−6(m−4)); conditional success probability is 1152/2^20+O(poly(m)2^(−εm)). Multiplying gives

    16 binom(m,4) · 1152 · 2^(−20) · 2^(−6(m−4))
    =294912 binom(m,4) 2^(−6m).

Two distinct partitions of this type (even on the same support) have join rank≥7: equality of ranks in a join would force the partitions identical. The union-support outside argument gives total intersection probability O(poly(m)2^(−7m)), and same weighted estimate in conjunction with an additional centralizer element. Hence the event union's coefficient is the sum, with no overcount at this order. Rank-six path7 contributes O(m³2^(−6m)), and other rank-six and higher cases as above. Uniform class tilt normalizes by E|Aut∩C(J)|=1+O(poly(m)2^(−3m)) from the rank-two mean. Thus the coefficient is identical, completing the proof.

This is only the first non-Lipschitz tail, at threshold>1; it does not claim a sharp coefficient for arbitrary distance thresholds or all large distortions.

## 6. Direct core checks and source links

The first script checks the literal internal core candidates for the 9-site path3+cycle6 and path7, recording colored versus unmarked minimum distances. The second counts the union and actual centralizer weights over all four compatible anti-involutions. No randomized inference enters the 1152 count; generic exterior control is the separate asymptotic proof above.

```js
function invol(n,pairs){let p=Array.from({length:n},(_,i)=>i);for(let [a,b] of pairs){p[a]=b;p[b]=a}return p}
function compose(a,b){return b.map(i=>a[i])}
function chart(J){let n=J.length,E=[],ix=Array.from({length:n},()=>Array(n)),o=[],sg=[];for(let i=0;i<n;i++)for(let j=i+1;j<n;j++){ix[i][j]=ix[j][i]=E.length;E.push([i,j])}let k=0;for(let s=0;s<E.length;s++)if(o[s]===undefined){let [i,j]=E[s],t=ix[J[i]][J[j]];o[s]=o[t]=k++;sg[s]=0;sg[t]=(s===t?0:+(J[i]<J[j]))}function A(mask){let T=Array.from({length:n},()=>Array(n).fill(0));for(let s=0;s<E.length;s++){let [i,j]=E[s],b=(mask>>o[s]&1)^sg[s];T[i][j]=b;T[j][i]=1-b}return T}return {E,o,sg,k,A}}
function dist(A,B,groupsA=null,groupsB=null,cap=2){let n=A.length,da=A.map(r=>r.reduce((a,b)=>a+b,0)),db=B.map(r=>r.reduce((a,b)=>a+b,0)),p=Array(n),opts=da.map((x,i)=>db.flatMap((y,j)=>Math.abs(x-y)<cap&&(!groupsA||groupsA[i]===groupsB[j])?[j]:[])),order=Array.from({length:n},(_,i)=>i).sort((i,j)=>opts[i].length-opts[j].length),best=cap;function f(k,used,c){if(c>=best)return;if(k===n){best=c;return}let i=order[k];for(let j of opts[i])if(!(used>>j&1)){let z=c;for(let t=0;t<k;t++){let s=order[t];z+=+(A[i][s]!==B[j][p[s]])}if(z<best){p[i]=j;f(k+1,used|1<<j,z)}}}f(0,0,0);return best}
function run(n,J,K,groups){let C=chart(J),E=C.E,cp=J.findIndex((j,i)=>j===i),cq=K.findIndex((j,i)=>j===i),DA=groups?.filter((_,i)=>i!==cp),DB=groups?.filter((_,i)=>i!==cq),constraints=E.map(([i,j],s)=>{let v=E.findIndex(([a,b])=>a===Math.min(K[i],K[j])&&b===Math.max(K[i],K[j]));return [C.o[s],C.o[v],(C.sg[s]^C.sg[v]^+(K[i]<K[j])),s]});let hist={},wit={},valid=0;const del=(A,i)=>A.filter((_,j)=>i!==j).map(r=>r.filter((_,j)=>i!==j));for(let mask=0;mask<1<<C.k;mask++){let bad=[];for(let [a,b,v,s] of constraints){if(((mask>>a&1)^(mask>>b&1))!==v){bad.push(s);if(bad.length>2)break}}if(bad.length!==2)continue;let T=C.A(mask);valid++;for(let e of bad){let [i,j]=E[e],U=T.map(r=>r.slice());U[i][j]^=1;U[j][i]^=1;let A=del(T,cp),B=del(U,cq),d=dist(A,B,null,null,5),d2=groups?dist(A,B,DA,DB,5):d,key=[d,d2].join(",");hist[key]=(hist[key]||0)+1;wit[key]??={mask,e:T.map((r,i)=>r.slice(i+1).join("")).join(""),flip:[i,j],scores:[A.map(r=>r.reduce((a,b)=>a+b)).sort((a,b)=>a-b),B.map(r=>r.reduce((a,b)=>a+b)).sort((a,b)=>a-b)]}}}return {n,J,K,k:C.k,valid,hist,wit}}
let J=invol(9,[[0,1],[3,4],[5,6],[7,8]]),K=invol(9,[[1,2],[4,5],[6,7],[8,3]]),R=compose(K,J),groups=[0,0,0,1,2,1,2,1,2];let r=run(9,J,K,groups);console.log(r);let J7=invol(7,[[1,2],[3,4],[5,6]]),K7=invol(7,[[0,1],[2,3],[4,5]]);let s=run(7,J7,K7,null);console.log(s);

```

```js
function invol(n,pairs){let p=Array.from({length:n},(_,i)=>i);for(let [a,b] of pairs){p[a]=b;p[b]=a}return p}
function compose(a,b){return b.map(i=>a[i])}
function chart(J){let n=J.length,E=[],ix=Array.from({length:n},()=>Array(n)),o=[],sg=[];for(let i=0;i<n;i++)for(let j=i+1;j<n;j++){ix[i][j]=ix[j][i]=E.length;E.push([i,j])}let k=0;for(let s=0;s<E.length;s++)if(o[s]===undefined){let [i,j]=E[s],t=ix[J[i]][J[j]];o[s]=o[t]=k++;sg[s]=0;sg[t]=(s===t?0:+(J[i]<J[j]))}function A(mask){let T=Array.from({length:n},()=>Array(n).fill(0));for(let s=0;s<E.length;s++){let [i,j]=E[s],b=(mask>>o[s]&1)^sg[s];T[i][j]=b;T[j][i]=1-b}return T}return {E,o,sg,k,A}}
function dist(A,B,groupsA=null,groupsB=null,cap=2){let n=A.length,da=A.map(r=>r.reduce((a,b)=>a+b,0)),db=B.map(r=>r.reduce((a,b)=>a+b,0)),p=Array(n),opts=da.map((x,i)=>db.flatMap((y,j)=>Math.abs(x-y)<cap&&(!groupsA||groupsA[i]===groupsB[j])?[j]:[])),order=Array.from({length:n},(_,i)=>i).sort((i,j)=>opts[i].length-opts[j].length),best=cap;function f(k,used,c){if(c>=best)return;if(k===n){best=c;return}let i=order[k];for(let j of opts[i])if(!(used>>j&1)){let z=c;for(let t=0;t<k;t++){let s=order[t];z+=+(A[i][s]!==B[j][p[s]])}if(z<best){p[i]=j;f(k+1,used|1<<j,z)}}}f(0,0,0);return best}
function run(n,J,K,groups){let C=chart(J),E=C.E,cp=J.findIndex((j,i)=>j===i),cq=K.findIndex((j,i)=>j===i),DA=groups?.filter((_,i)=>i!==cp),DB=groups?.filter((_,i)=>i!==cq),constraints=E.map(([i,j],s)=>{let v=E.findIndex(([a,b])=>a===Math.min(K[i],K[j])&&b===Math.max(K[i],K[j]));return [C.o[s],C.o[v],(C.sg[s]^C.sg[v]^+(K[i]<K[j])),s]});let hist={},wit={},valid=0;const del=(A,i)=>A.filter((_,j)=>i!==j).map(r=>r.filter((_,j)=>i!==j));for(let mask=0;mask<1<<C.k;mask++){let bad=[];for(let [a,b,v,s] of constraints){if(((mask>>a&1)^(mask>>b&1))!==v){bad.push(s);if(bad.length>2)break}}if(bad.length!==2)continue;let T=C.A(mask);valid++;for(let e of bad){let [i,j]=E[e],U=T.map(r=>r.slice());U[i][j]^=1;U[j][i]^=1;let A=del(T,cp),B=del(U,cq),d=dist(A,B,null,null,5),d2=groups?dist(A,B,DA,DB,5):d,key=[d,d2].join(",");hist[key]=(hist[key]||0)+1;wit[key]??={mask,e:T.map((r,i)=>r.slice(i+1).join("")).join(""),flip:[i,j],scores:[A.map(r=>r.reduce((a,b)=>a+b)).sort((a,b)=>a-b),B.map(r=>r.reduce((a,b)=>a+b)).sort((a,b)=>a-b)]}}}return {n,J,K,k:C.k,valid,hist,wit}}

let J=[1,0,2,4,3,6,5,8,7],C=chart(J),E=C.E,groups=[0,0,0,1,2,1,2,1,2],Ks=[];
for(let a of [1,-1])for(let b of [1,-1]){let R=Array(9);let X=[0,1,2],Y=[3,5,7];for(let i=0;i<3;i++){R[X[i]]=X[(i+a+3)%3];R[Y[i]]=Y[(i+b+3)%3];R[J[Y[i]]]=J[Y[(i-b+3)%3]]}let K=compose(R,J);if(K.some((j,i)=>K[j]!==i))throw Error("involution");Ks.push(K)}
let banks=Ks.map(K=>E.map(([i,j],s)=>{let v=E.findIndex(([a,b])=>a===Math.min(K[i],K[j])&&b===Math.max(K[i],K[j]));return [C.o[s],C.o[v],C.sg[s]^C.sg[v]^+(K[i]<K[j]),s]})),badUnion=new Map(),del=(A,i)=>A.filter((_,j)=>i!==j).map(r=>r.filter((_,j)=>i!==j));for(let mask=0;mask<1<<C.k;mask++){let T=null;for(let k=0;k<Ks.length;k++){let b=[];for(let [a,c,v,s] of banks[k])if(((mask>>a&1)^(mask>>c&1))!==v){b.push(s);if(b.length>2)break}if(b.length!==2)continue;if(!T)T=C.A(mask);let cp=2,cq=Ks[k].findIndex((x,i)=>x===i),A=del(T,cp),ga=groups.filter((_,i)=>i!==cp),gb=groups.filter((_,i)=>i!==cq);for(let e of b){let [i,j]=E[e],U=T.map(r=>r.slice());U[i][j]^=1;U[j][i]^=1;let d=dist(A,del(U,cq),ga,gb,2);if(d>1){badUnion.set(mask,(badUnion.get(mask)||0)+1);break}}if(badUnion.has(mask))break}}
let perms=a=>a.length<2?[a]:a.flatMap((x,i)=>perms(a.filter((_,j)=>i!==j)).map(p=>[x,...p]));let hs={};for(let mask of badUnion.keys()){let T=C.A(mask),count=0;for(let p of perms([3,5,7])){let g=Array.from({length:9},(_,i)=>i);for(let i=0;i<3;i++){g[[3,5,7][i]]=p[i];g[J[[3,5,7][i]]]=J[p[i]]}if(E.every(([i,j])=>T[i][j]===T[g[i]][g[j]]))count++}hs[count]=(hs[count]||0)+1}console.log({bad:badUnion.size,hs,Ks,weighted:Object.entries(hs).reduce((s,[k,v])=>s+Number(k)*v,0)});

```

Archive:
- [Center color-fiber theorem](https://github.com/eliottcassidy2000/each-problem/commit/d7896ab979a57705b44c42b2634af65f7aca70be) proves canonical deletion and exact order7 data. The rare tail now distinguishes typical cube allowance from exact metric distortion.
- [Rank-two simple degree correction](https://github.com/eliottcassidy2000/math/commit/5b559b452875cc901b079bb9a98be6525a609754) controls the joint-support near permutation errors. We use its rank graph with actual colored exterior constraints, not an independent relabeling approximation.
- [Folded one-deletion collision](https://github.com/eliottcassidy2000/math/commit/92d6519360b1606a31a187d440936fa69baa2246) demonstrates that full deck statistics are not adjacency data; here one particular deleted card metric is the retained observable.
- Eplett, [Self-Converse Tournaments](https://doi.org/10.4153/CMB-1979-004-6), reversing-involution structure, classical odd-order ordinary automorphism group. 
Next: enumerate weighted higher-distance tails and sharp maximal distortion. No implication for global Collatz or Gilbreath.
