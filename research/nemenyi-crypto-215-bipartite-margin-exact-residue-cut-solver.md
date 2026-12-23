# Note 215: exact modular bipartite tournament margin and cut solver

2026-12-23. [Source 000215](https://github.com/anthropics/crypto-notes/tree/main/notes/000215-modulo-orientations-from-networks), README and main idea/interval, electrical minimization, conductance realization, rounding, sharpness and zonotope arguments read; odd-cut splitting section sampled, formal build not rerun. The continuous theorem uses spanning-tree strength and least-energy boundary lifts; this transfer uses integral balancing to solve every instance on a complete bipartite host, including ones below the fractional threshold.

## Exact solver

Let K_(a,b) have shores A and B. Write x_i for row sums of the A-to-B 0/1 matrix, y_j for *column sums* of that matrix. In terms of outdegrees, the B-vertex outdegree is a-y_j. Prescribe any residues x_i modulo m, y_j modulo m, with the respective shore totals congruent. Define the allowable x_i values as numbers in [0,b] of their residue, and analogously y_j values in [0,a].

For each possible common total t, independently on each shore construct the **canonical least-concentrated lift**. Start all coordinates at their minimum allowed values, then repeatedly add m to a smallest coordinate that can still be increased without exceeding its upper bound, stopping at total t. If no permitted lifts exist or t is outside the feasible total interval, discard t. Ties give the same sorted multiset.

For fixed t the canonical lift simultaneously maximizes every sum of its k smallest coordinates and minimizes every sum of its k largest coordinates, over all possible lifts. Proof: possible increments on each coordinate form a chain, and for every convex function f the marginal cost f(z+m)-f(z) is nondecreasing with z. Thus the greedy increments (in increasing order of starting z, respecting the chains) minimize sum f simultaneously for all convex f. Taking f(z)=(z-lambda)_+ and using the standard variational formula for sums of largest coordinates proves the assertion. This also gives the majorization statement without supposing unconstrained integer scores or the existence of a common t.

For the canonical lifts let X_k be the sum of the k smallest x_i and Y_l the sum of the l largest y_j. For any pair of subsets U⊂A, W⊂B of sizes k,l, the number of arcs leaving U∪W in an orientation with those exact margins is

    sum_{i∈U} x_i - sum_{j∈W} y_j + l*(a-k).

Consequently the minimum such number over all nonempty proper sets is

    J(t)=min_{(k,l)≠(0,0),(a,b)} [X_k-Y_l+l(a-k)].

If t is feasible, its canonical lift maximizes J(t) simultaneously over every lift of total t. The whole residue instance has a solution iff some canonical J(t)>=0; its largest attainable guaranteed directed-cut value is max_t J(t) over realizable totals. A prescribed j>=1 means all cuts carry at least j outgoing arcs, hence strong connectivity when j=1. To justify realizability when J(t)>=0, use the bipartite 0/1 margin max-flow criterion: for all U,W, sum_{i∈U}x_i - sum_{j∈W}y_j <= |U|(b-|W|). This is exactly nonnegativity of the outgoing-cut expression for the complementary set. Integral network flow realizes the prescribed margins. Conversely every actual orientation satisfies the inequalities. Every orientation with those margins has the same cut counts.

Thus one searches at most floor(ab/m)+1 totals, each using a polynomial-time greedy construction and O(ab) cut-size tests rather than enumeration of edge assignments. This is an exact discrete rectangular counterpart to the recent complete-tournament score-lattice solver, but is not a uniform theorem for arbitrary host graphs.

## Lower threshold and finite frontier

For balanced K_(n,n), the plausible sharp all-compatible-residue threshold is n=2m-2 (m>=3). Proved lower bound n>=2m-2, with an explicit obstruction at n=2m-3 for all m>=3:

* m>=5: use row residues 0,(m-2) repeated n-1 times; use column residues m-2 repeated m-5 times and m-1 repeated n-m+5 times. Column coordinates are fixed because adding m exceeds n; row total is either (n-1)(m-2) or this plus m. The required column total is (n-1)(m-2)+2m. The residues are compatible modulo m, but no common actual total exists.
* m=3,n=3: all row residues zero; column residues 0,1,2. Each row is all-zero or all-one, so columns cannot have distinct residues.
* m=4,n=5: row residues all zero, column residues 0,1,2,2,3. Row sums are 0 or 4, so possible common totals are 8,12,16. At 8, column 3 requires more than the two nonzero rows; at 12 one column is 4 or 5 despite there being only three nonzero rows; at 16 a column is 5 despite only four nonzero rows.

Once all residues are realizable on a complete bipartite graph with each shore at least m-1, adjoining a vertex to one shore preserves the universal property: orient its incident edges to achieve its requested residue, then subtract their contributions at the old sites and use the hypothesis. Therefore the failures above also rule out a smaller universal balanced threshold (sizes below m-1 already miss some individual residue).

For m=3..6 the canonical solver proves all compatible pairs of sorted residue multisets at n=2m-2 realizable, and the same census independently agrees with direct exhaustive lift enumeration. At n=2m-3, compatible/sharp missing pairs counts: 22/2, 420/4, 11055/7, 335004/10. At n=2m-2: 45/0, 926/0, 24750/0, 753039/0. Because shore swapping transposes a matrix, count unordered shore pairs; within-shore permutations do not affect feasibility. Thus 1,125,261 compatible pairs at the two boundary levels were tested. The conjectural upper threshold for m>=7 remains unproved. The source's strength criterion directly gives all-compatible realizability on K_(n,n) at n>=2m since its edge-transitive strength is n²/(2n-1)>=m.

Replay:
```js
function vectors(n,m){let a=[];function r(v){if(v.length===n){a.push(v);return}for(let i=v.at(-1)||0;i<m;i++)r([...v,i])}r([]);return a}
function canonical(v,b,m){let d=[...v],s=d.reduce((a,b)=>a+b,0),out=new Map();for(;;){let a=[...d].sort((a,b)=>b-a),pref=[0],rhs=[0];for(let k=1;k<=a.length;k++){pref.push(pref.at(-1)+a[k-1]);rhs.push(a.reduce((u,x)=>u+Math.min(k,x),0))}out.set(s,{pref,rhs});let i=-1;for(let j=0;j<d.length;j++)if(d[j]+m<=b&&(i<0||d[j]<d[i]))i=j;if(i<0)return out;d[i]+=m;s+=m}}
for(let m=3;m<=6;m++)for(let n of [2*m-3,2*m-2]){let v=vectors(n,m),L=v.map(x=>canonical(x,n,m)),sum=v.map(x=>x.reduce((a,b)=>a+b,0)%m),cnt=0,bad=0;for(let i=0;i<v.length;i++)for(let j=i;j<v.length;j++)if(sum[i]===sum[j]){cnt++;let ok=false;for(let [s,x] of L[i]){let y=L[j].get(s);if(y&&x.pref.every((t,k)=>t<=y.rhs[k])){ok=true;break}}if(!ok)bad++}console.log({m,n,cnt,bad})}
```

## Crosswalk

* [S50 bipartite LRC parity and apex](https://github.com/eliottcassidy2000/math/commit/530ab82208831a28a5d986f333ba98510893e653): shore symmetry plus exact parity constraints, here with an independent integral margin budget.
* [Sharp bipartite deletion margin for Erdős 65](https://github.com/eliottcassidy2000/math/commit/a2e1b26dd6455543a9198f7ac25fd02be4d82bc1): distinct host-cycle geometry; the present rectangular certificate prices cut feasibility, not cycle-length realization.
* [S188/S189 Landau score-polytope merger](https://github.com/eliottcassidy2000/math/commit/6dffffd5a4b8b9c75a34762c273d94053e8de721): canonical sorted lift majorizes every candidate on each shore separately, but the common total is an extra register absent on the single tournament shore.
* Shannon's [complete tournament solver](https://github.com/eliottcassidy2000/math/commit/9e9fe7da583206a69ea2ae418dcb05c7939c868e) uses a fixed total. Here residue-compatible totals may be individually suppressed by degree caps. Riemann's sparse matching reduction uses the same rectangular margin geometry at a much more constrained host.

This is a partial advance on modular group-connectivity for a particular family, not a proof of the full Tutte flow conjectures or of the suggested large-m threshold.
