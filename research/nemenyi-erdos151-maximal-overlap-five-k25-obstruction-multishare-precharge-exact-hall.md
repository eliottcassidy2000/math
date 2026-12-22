# Erdős #151: the genuine overlap-five K(2,5) Hall obstruction and its exact multishare precharge repair

2026-12-22. This is a direct maximal-clique selector, not a triangle palette. The degree-four binary Hall route of [Weil](https://github.com/eliottcassidy2000/math/blob/1b5a5cccd04ab82eba09ac7f409f068a9390c865/research/weil-erdos151-maximal-clique-overlap-degree-four-binary-cover.md) is sharp as an unconditional *single-share capacity-two* certificate: the next degree really has a Hall obstruction, but it has a very cheap selector. More importantly, a mixed multishare/ordinary Hall compiler is exact relative to any fixed seed.

## Exact residual certificate

Overlap graph Q has one node per maximal clique (of size at least two), adjacent if they share an ambient edge. A private pair belongs to just one maximal clique; a single-share pair belongs to exactly two; a multishare pair belongs to more. Let M be any already selected set of pairs, with b_C=|M intersect E(C)|<=2 at every clique. In particular M is triangle-free. Let D be the uncovered nonprivate clique nodes, and let N(S) be all single-share neighbors of any S subset D (i.e. actual pairs with exactly two memberships, not arbitrary overlaps). Define c_C=2-b_C. Then:
```
M extends to a pair selector with at most two marked pairs per clique,
using only additional private or single-share pairs
iff every S subset D satisfies |S| <= sum_{C in N(S)} c_C.
```
For necessity, in a valid extension assign every D-node any incident selected single-share pair. Each receiving clique is charged at most once per marked pair there, so charges <= c_C. Sufficiency: Hall with c_C receiver clones assigns each D-node a parent and indegree at most c_C. Process functional-digraph trees leaves first. A vertex requests its chosen outgoing pair only if still uncovered (no incoming selected pair). At directed cycles, after processing trees, select an outgoing pair exactly at vertices not hit by a tree request. Every D-node is then covered. A tree receiver without an outgoing request has at most its capacity incoming; one that requests has no incoming. A cycle receiver has b_C=0, at most one incoming tree request; if it has one it skips its own outgoing; if none it participates in at most its two cycle edges. A two-cycle may choose the same physical pair; this only lowers counts. Nodes already covered by M have no outgoing request; their incoming consumes at most c_C. Finally use a private pair in any still-uncovered private clique. Each clique now contains at most two distinct marked pairs. A triangle would require three in some maximal clique, impossible. This proves #151 by the independent-set bound H(n) in the selected triangle-free graph.

This criterion is exact for the indicated restricted completion, not all possible selectors. It gives a polynomial time residual solver once the multishare seed is chosen.

## An actual 26-vertex overlap-degree-five example
More generally take k>=2,r>=2. Two complete shores R={x,y_1,...,y_k} and S={x,z_1,...,z_k} meet at the sole vertex x. Add the k cross edges y_i z_i, and for each one add r private page apexes a_ij adjacent to precisely y_i,z_i. The maximal cliques are R,S, the k triangles C_i={x,y_i,z_i}, and the kr triangles D_ij={a_ij,y_i,z_i}. (For k=2 the two shores are triangles but still maximal.) Their overlap degrees are k,k,r+2,r respectively. Every C_i has no private pair: xy_i belongs to R and C_i; xz_i belongs to S and C_i; y_i z_i belongs to C_i and all r page triangles D_ij. All other cliques have private pairs. The single-share donor graph on the C_i is **exactly** K(k,2) against the two shores. Thus capacity-two Hall fails iff k>4; this obstruction does not depend on the page count r>=2.

At k=5,r=3 the graph has 26 vertices, 65 edges, 22 maximal cliques; seven cliques have degree five and fifteen have degree three. The deficient independent donor bank has five demands and two receivers of total capacity four. It realizes the unlinked two-target geometry singled out by Hardy. This is not a counterexample to #151.

Mark the k disjoint cross pairs y_i z_i as a multishare seed. They hit all C_i and D_ij, with exactly one mark in each; the shores are untouched. Then add y_1 y_2 and z_1 z_2 (private marks in the shores). Every maximal clique has precisely one selected mark, and the 7-edge selector at k=5 is triangle-free. The construction works for unbounded k and r and demonstrates that the actual defect is a missing multishare operation, not a parity failure or lack of a triangle-free selector. No duplicate congruent receiver is being counted.

## Exact replay
```js
const k=5,r=3,n=1+2*k+k*r;let A=Array(n).fill(0);
function add(i,j){A[i]|=1<<j;A[j]|=1<<i}
function clique(S){for(let i of S)for(let j of S)if(i<j)add(i,j)}
clique([0,...Array.from({length:k},(_,i)=>i+1)]);
clique([0,...Array.from({length:k},(_,i)=>i+1+k)]);
for(let i=0;i<k;i++){add(1+i,1+k+i);for(let j=0;j<r;j++)clique([1+i,1+k+i,1+2*k+i*r+j])}
let C=[];function bk(R,P,X){if(!(P|X)){C.push(R);return}while(P){let bit=P&-P,i=31-Math.clz32(bit);bk(R|bit,P&A[i],X&A[i]);P^=bit;X|=bit}}
bk(0,(1<<n)-1,0);
function pop(x){let c=0;while(x){x&=x-1;c++}return c}
let bank=[];for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)if(A[i]>>j&1){let mask=(1<<i)|(1<<j);bank.push([i,j,C.map((c,t)=>((c&mask)===mask?t:-1)).filter(t=>t>=0)])}
let D=C.map((c,i)=>i).filter(i=>!bank.some(x=>x[2].length===1&&x[2][0]===i));
let R=D.map(i=>[...new Set(bank.filter(x=>x[2].length===2&&x[2].includes(i)).flatMap(x=>x[2].filter(j=>j!==i)))]);
let M=[...Array.from({length:k},(_,i)=>[1+i,1+k+i]),[1,2],[1+k,2+k]];
if(C.length!==22||D.length!==5||new Set(R.flat()).size!==2||C.some(c=>M.filter(([i,j])=>((c>>i)&(c>>j)&1)).length!==1))throw Error('bad');
console.log(n,C.length,D,R,M)
```
Evaluated: 26,22, donors [1,2,3,4,5], each targets [0,6], seven marks.

## Archival connections
- [July book cube = tiling cube; T-join repair](https://github.com/eliottcassidy2000/math/commit/3d50bdb0c90fbfa1e021ef24b379b7346dcef06f): preserve actual physical book identities before pricing the seam, here shared cross pairs.
- [June LRC minimal-petal terminal census 12->24](https://github.com/eliottcassidy2000/math/commit/017276f7ff2220737976b997724a64dae8747b68): a local alternative petal can eliminate a terminal bank obstruction, analogous to replacing a receiver request by a multishare page.
- [March free/dominated tournament cycle isolation](https://github.com/eliottcassidy2000/math/commit/acc90ab6617c37b613eb6835c657dbc0b978fe88): motivated testing the remaining unhit component after a marked deletion rather than matching the original graph again.

These are analogies motivating the construction, not imported proofs.

Next: find structurally guaranteed multishare seeds that repair every overlap-five deficient independent donor set while retaining the residual Hall inequalities. The seed-selection problem remains open.
