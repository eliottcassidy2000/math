# Exact base-three root-link component minimum for prime regular tournaments

For a regular tournament on n=2m+1 vertices, fix a vertex r. Its rooted cyclic-triple link has vertex set the other n−1 sites and an undirected edge uv iff r,u,v form a directed triangle. Write its outshore O and inshore I, both size m. Link edges are exactly arcs O→I. A tournament is prime if it has no proper module of size at least two.

**Theorem.** Among prime regular tournaments of order at least five with k connected components in a rooted cyclic-triple link, the minimum order is exactly
\[
n=5\cdot3^{k-1}\qquad (k\ge1).
\]
At that order there is an explicit tournament with root-link component sizes 4,10,30,90,... (k components). Thus the worst root's relative shore-sign ambiguity has a sharp base-three logarithmic component count. This is about the rooted link, not reconstruction of all within-shore arcs or the power of adaptive extra anchors.

## Lower bound

For a union of root-link components containing A outshore sites and B inshore sites, the number e of internal link edges is at least max(A(A+1),B(B+1))/2. Indeed each O site loses to the root and has total m wins; maximization of wins against O and excluding all outside I-link neighbors gives e≥A(A+1)/2. The mirrored argument holds for I. If a component has one shore count 1, then e≤ab and e≥b(b+1)/2 force b=1 (and vice versa); the two-site component together with r is a module. To see the last assertion: its O site has only one win on I and therefore beats all other O sites, while its I site has only one loss to O and therefore loses to all other I sites. Outside vertices see the three sites uniformly. Thus on a prime board each component has at least two vertices per shore.

For component sizes c_1≤⋯≤c_k and each sorted prefix with C=Σ c_i, Q=Σ c_i², the preceding bound and the bipartite capacity give
\[
C^2/8+C/4\le e\le Q/4,\quad Q\ge C^2/2+C.
\]
Also Q≤c_{\max}C gives c_max≥C/2+1, i.e. next c≥C_previous+2. With x=C+1, R=√(2x²−1−2Q), the next prefix inequality gives c≥x+R (choose the upper quadratic root using c≥C+2). Both x and R are nonnegative and R is coordinatewise increasing in existing sizes, since R²=4Σ_{i<j}c_i c_j+4C+1. Greedy induction starts with c_1≥4, x_1=5, R_1=√17. At the minimal integer prefix R²=x²−8 and x≥5, so ceil(x+R)=2x. Adjoining that minimal c updates x→3x and R²→9x²−8. Thus n=C_k+1≥5·3^(k−1).

## Exact attainment with one missing root-link contact

Let the paired shore group sizes be t_1=2 and t_i=5·3^(i−2) for i≥2. Then t_i=2M_{i-1}+1 for i≥2, where M_{i-1} is the sum of all previous group sizes. Put groups O_i,I_i of size t_i and one root r, so m=Σ t_i and n=2m+1.

Wire r→O and I→r. Cross-shore: all matched O_i→I_i, all unmatched I_j→O_i for i≠j. Within O orient arcs from smaller group index to larger; within I use the reverse ordering. Within the two-site groups use the forward edge; within each larger odd group use its regular cyclic interval (carousel) tournament. Choose ports o_i∈O_i and i_i∈I_i: for the two-site groups choose the winning O vertex and losing I vertex; for larger groups use the first named vertex. Now make just these changes:
* For each consecutive pair of group indices, reverse the arc o_i→o_(i+1) in O and the arc i_(i+1)→i_i in I.
* Reverse the single matched cross edge o_k→i_k at the last group.

The resulting root-link components are K_(t_i,t_i) for i<k, and K_(t_k,t_k) minus one edge for the last. They are all connected, including t_1=2 when k=1.

### Regularity

Before edits each O vertex in group i≥2 has t_i wins in I, m−M_{i−1}−t_i wins in later O groups, and (t_i−1)/2=M_{i−1} wins internally, hence m wins. Its I counterpart has one win at r, m−t_i cross wins, M_{i−1} earlier-shore wins, and M_{i−1} internal wins, hence m. In group 1 only the chosen O winner has one extra win and the chosen I loser has one missing win. Each O-chain reversal transfers one win from the smaller-index port to the next; each I-chain reversal transfers one win in the reverse direction (from larger-index port to smaller). Thus all errors are moved to the last ports; reversing their cross edge removes the O excess and adds the I missing win. For k=1 the cross edit resolves the initial defects directly. The root has m wins throughout.

### Primeness

Each odd carousel group is prime: both neighborhoods of every vertex are transitive, hence any proper module lies in a transitive neighborhood of an outside vertex. In a regular tournament a module is internally regular, and a transitive regular tournament is a singleton. The two-site group has no proper nonsingleton submodule.

A module avoiding r must lie in one shore, since r distinguishes O from I. If it meets two groups in that shore, a vertex in the other shore of either group distinguishes them (choose a nonmissing matched contact; groups have at least two vertices). Thus the module lies within one group. Internal primeness leaves only an entire group, but a chain-reversed port contact to an adjacent group distinguishes its port from every other member. If k=1 instead, the missing last cross edge distinguishes the full group. Thus no proper module avoiding r exists.

If a nonsingleton module contains r, it must contain entire connected link components: a cyclic triple through r cannot have exactly one of its two other vertices in a module containing r. Hence its group-index set is a nonempty union of matched components. If it contains a later group and omits an earlier group, some ordinary within-O arc from the omitted to the chosen group survives (at most one edge between them is reversed, sizes≥2). This contradicts the fact r beats that omitted O vertex. Therefore the group-index set is an initial segment. Every proper nonempty initial segment is broken by the reversed O-port edge at its boundary: that outside O port beats an inside O port but loses to r. The full set gives only the trivial full module. This proves primeness for every k.

The lower bound and this construction coincide, with component sizes 2t_i, so the logarithmic base and exact constant are sharp at the extremal orders.

## Sharp sign ambiguity, not merely maximum number of components

Fix the *named* link graph of the constructed board. Each component K_(t_i,t_i) admits an automorphism exchanging its two shores. For the last component with one missing edge, choose an exchanging bijection that swaps the two endpoints of that missing edge. Apply any subset of the k independent exchanging permutations, fixing the root and all other components, as a relabeling of the tournament. Each resulting board is prime and regular, keeps exactly the same named rooted link graph and the same named scores, but realizes the chosen independent shore signs. Every assignment of shore signs occurs, since the link component is connected and hence its bipartition is unique up to exchange. There are precisely 2^k different labeled shore assignments, or 2^(k−1) modulo simultaneous global converse. Consequently the rooted link needs at least k−1 additional binary bits in the worst case at these exact extremal orders to recover the shore assignment modulo global converse; conversely that many sign bits suffice. This concerns shore assignment only, not named orientation within the shores or orientation reconstruction up to arbitrary relabeling (indeed the witnesses here are relabelings).

## Exact replay and archive

Constructed and directly checked n=5,15,45,135, all scores m, exact link component lists [4], [4,10], [4,10,30], [4,10,30,90]. Independent prime test by deterministic module closure of every pair (10,105,990,9045 pairs): a vertex distinguishing two already-closed members must be included in every module containing the initial pair; iteratively close against one fixed member. Every pair closes to the full vertex set. The proof does not rely on finite checks.

This develops the old [rooted observation graph](https://github.com/eliottcassidy2000/math/commit/4a4913a5531c24b8aa9029a97034142a98e39cfb), [Petersen incidence and regular critical group](https://github.com/eliottcassidy2000/math/blob/42475faa2bb9d4d493ff61068f4913c0dae9c312/research/petersen-opposite-triangle-vertices-critical-group-transfer.md), and [one-root carousel repair](https://github.com/eliottcassidy2000/each-problem/commit/d672b44fac58ecce0486c7a8341e397ceed0202a). The named component links illustrate precisely which sign assignments are retained by one rooted C3 projection. No all-root reconstruction beyond the known named-triple theorem is claimed, nor any unrestricted Chan–Pak conclusion.

### Replay

```javascript

function build(k){let sizes=[2];for(let i=1;i<k;i++)sizes.push(5*3**(i-1));let m=sizes.reduce((a,b)=>a+b,0),n=2*m+1,O=[],I=[],p=1;for(let s of sizes){O.push(Array.from({length:s},(_,i)=>p+i));p+=s}for(let s of sizes){I.push(Array.from({length:s},(_,i)=>p+i));p+=s}let A=Array.from({length:n},()=>new Uint8Array(n));function arc(a,b){A[a][b]=1;A[b][a]=0}for(let i=0;i<k;i++){for(let a of O[i])arc(0,a);for(let a of I[i])arc(a,0);for(let L of [O[i],I[i]])for(let a=0;a<L.length;a++)for(let b=a+1;b<L.length;b++){if(L.length===2||b-a<=(L.length-1)/2)arc(L[a],L[b]);else arc(L[b],L[a])}for(let j=0;j<k;j++)for(let a of O[i])for(let b of I[j]){if(i===j)arc(a,b);else arc(b,a)}}
for(let i=0;i<k;i++)for(let j=i+1;j<k;j++){for(let a of O[i])for(let b of O[j])arc(a,b);for(let a of I[i])for(let b of I[j])arc(b,a)}
// On O: selected port 0, including the 2-block winner; on I: port 1 in the 2-block (loser), otherwise 0.
let op=O.map(L=>L[0]),ip=I.map((L,i)=>L[i===0?1:0]);
if(k===1){arc(ip[0],op[0])}else{for(let i=0;i<k-1;i++){arc(op[i+1],op[i]);arc(ip[i],ip[i+1])}arc(ip[k-1],op[k-1])}
let scores=A.map(row=>row.reduce((a,b)=>a+b,0));if(scores.some(x=>x!==m))throw Error(JSON.stringify({k,scores}));let link=Array.from({length:n},()=>[]);for(let i=1;i<n;i++)for(let j=i+1;j<n;j++)if(A[0][i]===A[i][j]&&A[i][j]===A[j][0]){link[i].push(j);link[j].push(i)}let seen=new Set,comps=[];for(let i=1;i<n;i++)if(!seen.has(i)){let q=[i];seen.add(i);for(let x of q)for(let y of link[x])if(!seen.has(y)){seen.add(y);q.push(y)}comps.push(q.length)}if(comps.length!==k||comps.some((x,i)=>x!==2*sizes[i]))throw Error('link');
function closure(i,j){let S=new Set([i,j]),q=[i,j];for(let l=1;l<q.length;l++){let v=q[l];for(let w=0;w<n;w++)if(!S.has(w)&&A[w][i]!==A[w][v]){S.add(w);q.push(w)}}return S.size}
let bad=0;for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)if(closure(i,j)!==n)bad++;if(bad)throw Error('module '+bad);return {k,n,comps,prime:bad===0,checkedPairs:n*(n-1)/2}}
console.log([build(1),build(2),build(3),build(4)])

```
