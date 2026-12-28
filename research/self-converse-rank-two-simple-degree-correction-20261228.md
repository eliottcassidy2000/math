# Rank-two correction to the simple blue/black degree law of self-converse tournaments

**PROVED asymptotic through the full first exceptional scale**, with exact near-permutation replay. Extends the [parity-sensitive leading degree law](https://github.com/eliottcassidy2000/each-problem/commit/1f9c044301958c21a60ade96f76937f098189b10), originally motivated by [March 22 S20ce](https://github.com/eliottcassidy2000/math/commit/1e470aea44dcca3ff493a68391c087a072731562). Distinguish raw physical marks, simple nonloop ordinary neighbors, and the converse-folded graph.

Let n=2m+e, e=0 or1, N=binom(n,2), and choose a uniform SC ordinary isomorphism class. Let B,K be its simple degrees to SC and non-SC classes respectively. For some absolute C,

    E B = m − 1[e=0] m 2^(1−m)
          + 2^(−e−1) binom(m,2) 4^(2−m) + O(n^C 2^(−3m)),

    E K = N−m − 2^(1−e) binom(m,2) 4^(2−m)
          − 2e m² 4^(1−m) + O(n^C 2^(−3m)).

Crucially the uniform-class tilt uses **Aut∩C(J)**, not the entire ordinary automorphism group. A cyclic center triple has ordinary automorphism group C3 but its reversing involution acts by inversion, so it has trivial centralizer in that group. This changes the odd-center coefficient.

## 1. Near ordinary permutations control all physical SC marks, loops and collisions

Fix the reversing involution J=(01)(23)... with optional center, and use its uniform independent binary chart: for each unordered pair of mirror pairs use two bits, each mirror internal arc one bit, and each pair-to-center one bit. The existence of reversing involutions and odd ordinary automorphism group is classical; see Eplett, [Self-Converse Tournaments, 1979](https://doi.org/10.4153/CMB-1979-004-6), first-page group argument. All reversing involutions are conjugate under ordinary Aut (their product has odd order, whose suitable power conjugates them).

For a permutation g, let d_T(g) be the number of unordered arc positions whose orientation disagrees under g. A loop requires d_T(g)=1; equality of two distinct physical flip targets requires d_T(g)=0 or2. Conversely the possible loop and collision equations are exactly the respective mismatch sets. If a flipped child is SC it has reversing involution J', and d_T(J'J)≤2. In particular if J' exactly reverses T, its *fixed edge* flips to SC; it is incorrect to count only anti-mismatch-two repairs. All relevant phenomena are therefore controlled by permutations g with d_T(g)≤2. No separate near-conjugacy approximation is necessary.

Let P(g) be the join partition of the orbit partitions of g and JgJ, with rank r=n−#blocks, supported on its nonsingleton blocks S, of size k≤2r. S is J-invariant. For any common outside mirror pair, its cross arcs are k independent bits, one per vertex of S toward a chosen outside endpoint. Exact agreement under g at both endpoints requires the binary row to be constant on P(g), costing r bits. For d_T(g)≤2 at most two outside-pair blocks can contain errors; all others satisfy that row condition.

**Higher rank is negligible.** For k≤n/8, for each g and prescribed at most two faulty outside pairs, the cost is at least r(m−k/2−2) bits (rounding down only weakens this). The union bound over faulty positions is polynomial, over support and permutations at most n^{O(k)}. Since k≤2r, the r=3 terms cost 3m−O(1) and larger r have progressively more exponential margin (for r≥4, k≤n/8 gives cost ≥7rm/8−O(r)). Thus the sum of near-permutation probabilities over r≥3 in this small-support range is O(n^C 2^(−3m)). Rank-two or rank-one+rank-two simultaneous events whose join partition has rank≥3 have the same bound by applying the row constraints to the union of their at most finitely many moved sites and allowing four faulty outside pairs.

For large support k>n/8, g itself moves at least k/2 vertices. If d_T(g)≤2, at most two vertices have g(i)=J(i): three such vertices already force three orientation errors, as J reverses every ordered arc. The number of unordered positions sent by g to their own J-orbit is at most binom(n−|supp(g)|,2)+O(n), since g(e)=e requires two fixed vertices or a 2-cycle, while g(e)=J(e) requires two J-matching vertices or a 2-cycle of J^−1 g. Hence Ω(n²) comparisons join distinct J-chart variables. Their equality equations form an affine graph of bounded degree (each chart variable represents at most two physical positions, and g permutes positions). The rank is at least half the number of nonisolated vertices, hence Ω(n²); deleting two faulty comparisons does not affect this order. Union over n! permutations and polynomial error choices is negligible. The same bounds control the **sum** of exact centralizer automorphism probabilities, not just probability of any one, which is needed for class tilting.

Distinct surviving rank≤2 partitions cannot overlap except two mirror twin rank-one events (impossible), or a rank-two partition containing a mirror rank-one block. The latter is either two mirror pair blocks (no rank-two event as below) or the odd center triple (mirror twin forbidden); any other overlap has join rank≥3. Thus outside O(n^C 2^(−3m)), the local event ledger below is isolated. In taking expectations, intersections between candidate event records may simply be discarded at this error scale.

## 2. Complete rank-one and rank-two local list

The partition is J-invariant. Rank one must be a mirror pair; swapping it gives distance1 precisely if it is an ordinary twin pair, possible only when e=0 (center always excludes it). Probability per pair 2^(1−m), because one independent equality per other mirror pair. This loop decreases B by one, K unchanged. Two mirror twins cannot coexist: swapping both would reverse all four mutual cross arcs, whereas commuting separate twin swaps would only affect their two internal arcs.

Rank two has either one three-site block or two two-site blocks.

### Odd center triple (only e=1)

The three-site block must be J-invariant, hence exactly the center plus one mirror pair. All three sites must have the same row to every outside vertex. To see the necessity under a near permutation, a transposition has intrinsic mismatch at least1 and fails an outside-pair block in at least2 comparisons; a 3-cycle fails a nonconstant row at both endpoints of the outside pair, costing4. Thus no defective outside block survives. Probability p3=4^(1−m); the four internal J-chart orientations split equally between transitive and cyclic triangles.

* Transitive triple: mirror edge is the extreme arc. Its flip creates a cyclic triangle (one SC neighbor); the other two flips are ordinary twin swaps, hence loops. Nothing else is identified. Relative to B=m, K=N−m, correction (0,−2), centralizer order1.
* Cyclic triple: all three internal flips produce the same transitive triangle class, one SC neighbor. The cyclic ordinary automorphism permutes the three cross marks to each outside vertex in a triple, so the black degree loses another two per outside vertex. Correction (0,−2−4(m−1)), ordinary Aut order3 but J inverts it and centralizer order1.

Both orientations contribute two extra nonmirror physical SC marks, including loops or identical targets. Cyclic case uses the other two exact reversing involutions, each fixing its repaired edge.

### Two disjoint two-site blocks

If J fixes both blocks individually these are two original mirror pairs; swapping both reverses their two internal and all four cross arcs, distance≥6, so no rank-two near permutation in this partition.

Else J exchanges the two blocks. They are an alternative pairing of two original mirror pairs; two possibilities per chosen support. Write σ for the two block swaps and J'=σJ for the competing reversing involution. All outside rows must be constant on the new two blocks: swapping just one block costs≥1 internally, while any nonconstant outside pair adds≥2; swapping both costs≥2 internally and at least4 in a nonconstant block (because σ commutes with J). Therefore no defective outside blocks survive. Probability p4=4^(2−m)2^(−e): two independent equalities per outside mirror pair, and if there is a center one equality in the pair-to-center bits. The chart on four internal vertices has sixteen masks. For each specific alternative pairing these split:
* 4 uniform cross-block (constant): both new block swaps are ordinary twins, so both nonmirror repair marks become loops; correction (0,−2).
* 4 checkerboard cross-block (nonconstant but preserved by simultaneous swap): σ disagrees on exactly the two internal arcs of the new pairing; their flips are both SC under J' and are isomorphic to each other by σ. Therefore one new distinct SC neighbor, both black marks removed: correction (+1,−2).
* 8 other masks: no near permutation or SC repair of this partition.

These counts are direct (see code and chart enumeration). All four-site cases have centralizer order1. The two re-matchings on one support have distinct partitions whose join rank is3; their exterior conditions intersect only on the discarded higher-rank scale.

## 3. Averaging and class tilt

In the fixed J chart, mirror twin expectation is exact m2^(1−m) when e=0. There are e·m possible center triples each probability p3 with equally likely internal cases. Their average black deficit is (2+(2+4(m−1)))/2=2m; blue correction zero. There are 2 binom(m,2) possible alternative pairings each probability p4 outside, with 1/4 checkerboard and 1/4 constant cases. Thus blue correction (1/2)binom(m,2)p4, black deficit 2 binom(m,2)p4. This gives the announced coefficients.

For completeness the expected **raw count of extra nonmirror SC marks**, including loops, is 2e m p3+2 binom(m,2)p4+O(n^C2^(−3m)). The exact cyclic center case is necessary for the leading factor 2.

The fixed-chart distribution of ordinary SC classes is proportional to 1/|Aut∩C(J)|, as all reversing involutions are conjugate. Uniform class sampling tilts by this centralizer order. On every isolated local case centralizer order is one (including cyclic center). The earlier sum estimate bounds E(|Aut∩C(J)|−1)=O(n^C2^(−3m)), as a nonidentity centralizer automorphism must have higher rank. Tilting changes mean degrees by at most O(n^C2^(−3m)), absorbing N. In particular there is no rank-two centralizer-weight correction even though the total ordinary automorphism weight can already have one. This proves the stated class formulas.

Folding by converse pairs the non-SC neighbor classes, so the SC vertex's folded blue degree is B and folded black degree K/2. This is not a claim about global non-SC vertex degree distribution.

## 4. Exact checks

The following replay directly enumerates every near permutation at Hamming dist ≤2 in seeded J charts (score differences give only a necessary pruning condition; incremental literal arc mismatches are exact). Loop and collision quotient and all anti-involution SC tests are computed from the full near list, not inferred from the proposed local categories. It tests 600 generated boards with m4..6, both parities, including forced local rare configurations. The declared exclusions remove boards with multiple low-rank records or a genuine higher-rank near permutation. On the 440 isolated boards, all simple degrees and full ordinary Aut counts match: 186 plain,44 twin,67 constant,72 checkerboard,31 transitive center,40 cyclic center. This finite replay controls the local ledger; asymptotic truncation is proved separately above.

```js

function randGen(seed){return()=>{seed^=seed<<13;seed^=seed>>>17;seed^=seed<<5;return seed>>>0}}
function chart(m,e,rand){let n=2*m+e,J=Array.from({length:n},(_,i)=>i<2*m?i^1:i),A=Array.from({length:n},()=>Array(n).fill(-1));for(let i=0;i<n;i++)A[i][i]=0;function set(i,j,b){A[i][j]=b;A[j][i]=1-b;A[J[i]][J[j]]=1-b;A[J[j]][J[i]]=b}for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)if(A[i][j]===-1)set(i,j,rand()&1);return {A,J,set}}
function ds(n){let p=Array.from({length:n},(_,i)=>i),f=i=>p[i]===i?i:p[i]=f(p[i]);return {f,join:(a,b)=>p[f(a)]=f(b)}}
function near(A,J){let n=A.length,d=A.map(r=>r.reduce((a,b)=>a+b,0)),opts=d.map(a=>d.flatMap((b,j)=>Math.abs(a-b)<=2?[j]:[])),ord=Array.from({length:n},(_,i)=>i).sort((i,j)=>opts[i].length-opts[j].length),p=Array(n).fill(-1),out=[];function rec(k,used,err){if(k===n){let g=p.slice(),D=ds(n);for(let i=0;i<n;i++){D.join(i,g[i]);D.join(J[i],J[g[i]])}out.push([g,err,n-new Set(Array.from({length:n},(_,i)=>D.f(i))).size]);return}let i=ord[k];for(let j of opts[i])if(!(used>>j&1)){let tmp=err.slice();for(let l=0;l<k&&tmp.length<=2;l++){let s=ord[l];if(A[i][s]!==A[j][p[s]])tmp.push([i,s])}if(tmp.length<=2){p[i]=j;rec(k+1,used|1<<j,tmp)}}}rec(0,0,[]);return out}
function degrees(A,J,N){let n=A.length,E=[],ix=Array.from({length:n},()=>Array(n));for(let i=0;i<n;i++)for(let j=i+1;j<n;j++){ix[i][j]=ix[j][i]=E.length;E.push([i,j])}let D=ds(E.length),loop=[],sc=[];for(let [g,err] of N){if(!err.length)for(let k=0;k<E.length;k++){let [i,j]=E[k];D.join(k,ix[g[i]][g[j]])}if(err.length===1)loop.push(ix[err[0][0]][err[0][1]]);if(err.length===2){for(let t=0;t<2;t++){let a=err[t],b=err[1-t];D.join(ix[a[0]][a[1]],ix[g[b[0]]][g[b[1]]])}}let p=J.map(i=>g[i]);if(p.some((j,i)=>p[j]!==i))continue;let bad=E.filter(([i,j])=>A[i][j]===A[p[i]][p[j]]);if(!bad.length)for(let [i,j] of E)if(p[i]===j&&p[j]===i)sc.push(ix[i][j]);if(bad.length===2)for(let [i,j] of bad)sc.push(ix[i][j])}let L=new Set(loop.map(D.f)),B=new Set(sc.map(D.f)),classes=new Set(E.map((_,i)=>D.f(i)));for(let x of L){B.delete(x);classes.delete(x)}return [B.size,classes.size-B.size,N.filter(x=>!x[1].length).length]}
function local(A,J){let n=A.length,m=n>>1,e=n&1,L=0,events=[];for(let i=0;i<2*m;i+=2)if(Array.from({length:n},(_,j)=>j).every(j=>j===i||j===i+1||A[i][j]===A[i+1][j]))L++;
if(e)for(let i=0;i<2*m;i+=2){let S=[i,i+1,n-1];if(Array.from({length:n},(_,j)=>j).every(j=>S.includes(j)||S.every(k=>A[k][j]===A[S[0]][j]))){let cyc=S.every(k=>S.reduce((s,j)=>s+A[k][j],0)===1);events.push(cyc?"cyc":"trans")}}
for(let i=0;i<2*m;i+=2)for(let j=i+2;j<2*m;j+=2)for(let q=0;q<2;q++){let X=[i,j+q],Y=[i+1,j+1-q],S=X.concat(Y);if(!Array.from({length:n},(_,k)=>k).every(k=>S.includes(k)||(A[X[0]][k]===A[X[1]][k]&&A[Y[0]][k]===A[Y[1]][k])))continue;let b=X.flatMap(a=>Y.map(c=>A[a][c]));if(b[0]!==b[3]||b[1]!==b[2])continue;events.push(b[0]===b[1]?"constant":"checker")}
return {L,events}}
let rand=randGen(4599487),checks={},skip=0;for(let m=4;m<=6;m++)for(let e of [0,1])for(let t=0;t<100;t++){let {A,J,set}=chart(m,e,rand),n=A.length,kind=t%3;if(kind===1&&e){let S=[0,1,n-1];for(let j=2;j<2*m;j+=2){let b=rand()&1;for(let i of S)set(i,j,b)}}
if(kind===2){let X=[0,2],Y=[1,3];for(let j=4;j<2*m;j+=2){let a=rand()&1,b=rand()&1;for(let i of X)set(i,j,a);for(let i of Y)set(i,j,b)}if(e){let a=rand()&1;for(let i of X)set(i,n-1,a)}let a=rand()&1,b=rand()&1;set(X[0],Y[0],a);set(X[0],Y[1],b);set(X[1],Y[0],b);set(X[1],Y[1],a)}
let l=local(A,J);if(l.events.length+l.L>1){skip++;continue}let N=near(A,J);if(N.some(x=>x[2]>=3)){skip++;continue}let [blue,black,aut]=degrees(A,J,N),B=m-l.L,K=n*(n-1)/2-m,G=1,typ=l.events[0]??(l.L?"twin":"plain");if(typ==="constant")K-=2;if(typ==="checker"){B++;K-=2}if(typ==="trans")K-=2;if(typ==="cyc"){K-=2+4*(m-1);G=3}
if(blue!==B||black!==K||aut!==G)throw Error(JSON.stringify({m,e,typ,l,actual:[blue,black,aut],want:[B,K,G],A,N}));checks[typ]=(checks[typ]||0)+1}console.log({checks,skip})

```

## 5. Bridges and limits

March [blue/black inversion](https://github.com/eliottcassidy2000/math/commit/1e470aea44dcca3ff493a68391c087a072731562) observed the finite parity shift. [Leading class degree](https://github.com/eliottcassidy2000/each-problem/commit/1f9c044301958c21a60ade96f76937f098189b10) gives the mirror twin term; the present rank-two ledger converts named repair marks into actual simple targets. [Odd SC chart symmetry](https://github.com/eliottcassidy2000/abstract-structures/commit/e4b7c1926131ab0efe769f2bdc6be411da202323) distinguishes one conjugacy orbit from one actual reversing involution. [Class and pointed measure equivalence](https://github.com/eliottcassidy2000/abstract-structures/commit/38f1198ca1d7dba993020d5ef6cc1f06b597facf) identifies centralizer tilt, not full automorphism tilt. [SC seam cubes](https://github.com/eliottcassidy2000/each-problem/commit/5dec1fdb0d2feec3e981f5747dade10576df85c4) retain an entire coordinate contracted by mirror twins; here alternative pairings generate a new local SC color adjacency or two loops. No global extremal Hamilton theorem, unrestricted Collatz, or Gilbreath conclusion.
