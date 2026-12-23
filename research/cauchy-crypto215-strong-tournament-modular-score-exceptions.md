# Strongly connected modular score lifts: the exact exceptional residues at the last two rungs

2026-12-23 Cauchy. Continues the contemporaneous complete-graph residue lifting result in the Slack reading of [crypto-notes 000215](https://github.com/anthropics/crypto-notes/tree/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000215-modulo-orientations-from-networks). Its general theorem uses strength >m for strong orientations; the complete-graph lattice lets us count the failures, not just give a threshold. This is pure tournament theory.

**Result.** For m>=2 let A(n,m) be labelled outdegree residue vectors modulo m with sum congruent to binom(n,2). There are m^(n-1). Those with NO strongly connected tournament realization number:
    n=2m+1 or larger: 0;
    n=2m: m (exactly the constant residue vectors);
    n=2m-1: 2[C(3m-2,m-1)-1]-(2m-1)(m-1).
In the last case m=3,4,5 give 30,217,1392 exceptions respectively. In particular the least eventual order for universal strong realization is 2m+1. This sharpens the general orientation theorem in a different direction from the ordinary (possibly nonstrong) tournament threshold 2m-1 found by the peer.

## 1. Unique minimal majorization lift

Lift the prescribed residues to integers D_i with sum binom(n,2), then center x_i=D_i-(n-1)/2. Whenever x_v-x_u>m, transfer m from v to u. The squared Euclidean norm strictly decreases, so this terminates at a balanced lift of range <=m. Each transfer also weakly decreases every largest-t sum (it replaces two extremes by two intermediate numbers with the same sum).

All balanced lifts of the same labelled residues have identical sorted multisets: if two such centered lifts differ at i and j in opposite directions, their changes are at least m and -m. Range <=m at both ends forces the changes exactly +/-m and the initial entries respectively at the minimum and maximum, difference m. Hence changes merely swap extreme entries in a common residue class. Thus every balanced lift is minimal in majorization among arbitrary integer lifts.

By Landau's score criterion, the centered vector is realizable iff for every proper subset of size t its sum is <=t(n-t)/2. It is realizable by a STRONG tournament iff these are all strict. Indeed equality is an all-outward cut in every realizing tournament, and every nonstrong tournament has a source strongly connected component with that property. Strict inequalities are retained under the above balancing transfers. Hence strong realizability is equivalent to checking the unique balanced sorted lift; no other lift can rescue a boundary equality.

## 2. The even and higher rungs

Let t entries have sum S, with x-range <=m and total zero. Difference of means on the selected and complementary part is nS/[t(n-t)]<=m, so S<=m t(n-t)/n. At n>2m this is strictly below Landau's threshold. At n=2m equality can occur only if every selected entry equals the maximum, every remaining entry equals the minimum, and they differ by m: all share a single residue. Conversely the balanced scores for a constant residue vector have two integer levels differing by m, since mean (2m-1)/2 is a half-integer, and they force equality. Both components at equality are regular of odd sizes: for residue r in {0,...,m-1}, low score r occurs 2r+1 times and high r+m occurs 2m-2r-1 times. The low block is dominated by the high one.

## 3. The odd rung has a complete composition census

Take n=2m-1 so centered coordinates are integers. Let their minimum be -z, with z integer and z>=0. For a largest-t sum S,
    S <= min(t(m-z),(n-t)z).
For t=2s even, s>=1, this is strictly less than t(n-t)/2 unless z=s and every coordinate in the complementary part equals -s. For z<=s-1 use the second bound, for z>=s+1 use the first. For odd t=2u+1, the analogous equality occurs only at z=u+1 with every top coordinate m-u-1. In both cases equality reaches the Landau bound, not beyond. So every residue vector is realizable.

Count the first (even t) equality kind. Fix s in 1..m-1. Exactly n-2s coordinates equal -s. The other 2s coordinates are m-s-a_j where a_j>=0 and sum a_j=s. At least one a_j is zero, so the range really is m; positive deficits are <=s<m, so no modular alias inside their positive values. The labelled centered residues are:
- all but r positions: anchor -s mod m;
- the r named positions: -s-a_j mod m, for positive a_j summing to s.
Here 1<=r<=s, and all such assignments are realized by the balanced lift (choose any needed number of anchor entries to be the lower score). Thus the count for s is sum_r C(n,r)C(s-1,r-1)=C(n+s-1,s). Distinct s give disjoint residue vectors by uniqueness of the balanced sorted lift. Summing over s gives C(n+m-1,m-1)-1.

The odd t equality kind is exactly the reflection (converse tournament) of the even t kind, so it has the same total. A vector has both iff the balanced multiset for its s has exactly n-2s minima and exactly 2s-1 maxima. This leaves precisely one interior coordinate; equivalently r=1 and its single positive deficit is s. There are n such labelled residues for each s, n(m-1) total. Inclusion-exclusion proves the displayed exception count.

This also gives an SCC law for the *balanced* score lift in every exceptional residue class: there are exactly two SCCs for precisely one equality kind, and exactly three when both occur. This follows because a proper equality identifies a cut between SCCs, and any cut between SCCs is an equality. In the two-equality case the outer SCCs are odd regular tournaments of orders n-2s and 2s-1; the middle is a singleton. The counts of residue vectors with canonical three-component versus two-component structure are respectively n(m-1) and 2[C(3m-2,m-1)-1]-2n(m-1). This does not claim that a nonbalanced realization has the identical SCC decomposition.

## 4. Historical mechanisms
- [March Erdős-Gallai/Landau merger](https://github.com/eliottcassidy2000/math/commit/6dffffd5a4b8b9c75a34762c273d94053e8de721): inequality facets and strong score fibers are exactly what the parity-constrained Voronoi lift touches.
- [March permutohedron merger](https://github.com/eliottcassidy2000/math/commit/72d1d8dd7075da097c53ddac812f1ed423956242): score projection of the tournament cube to the graphical zonotope; the new count enumerates modular cosets with no strict-interior lattice representative at the final two rungs.
- [Abstract-structures direct score transfer](https://github.com/eliottcassidy2000/abstract-structures/commit/150ce566a50088f558b33eef896d948cd57242b1): retaining named vertices and the direction of an actual transport is distinct from an unlabelled target score class. Here a transfer of m units within a residue coset selects the canonical extremal score; no assertion that one arc flip realizes that modular move.

The external proof's tree-packing condition gives for the complete graph K_n strength n/2, hence n>2m suffices for strong realization. The exact failures at n=2m and n=2m-1 are the new contribution. Other graph families or prescribed strongly connected subgraphs are not covered.

## Exact replay
477,722 labelled residue vectors, all three rungs for m=2,3,4 and odd rung for m=5. JS (text=console.log):
```js
const C=(n,k)=>{let r=1n;for(let i=1;i<=k;i++)r=r*BigInt(n-i+1)/BigInt(i);return r};
function balanced(a,m,n){a=a.slice();let diff=a.reduce((x,y)=>x+y,0)-n*(n-1)/2;while(diff){let j=0;for(let i=1;i<a.length;i++)if(diff>0?a[i]>a[j]:a[i]<a[j])j=i;let step=diff>0?m:-m;a[j]-=step;diff-=step}for(;;){let u=a.indexOf(Math.min(...a)),v=a.indexOf(Math.max(...a));if(a[v]-a[u]<=m)break;a[v]-=m;a[u]+=m}return a.sort((a,b)=>b-a)}
let out=[],checks=0;for(let m=2;m<=5;m++)for(let n=2*m-1;n<=2*m+1;n++){if(m===5&&n!==9)continue;let total=m**(n-1),bad=0;for(let k=0;k<total;k++){let j=k,a=[],s=0;for(let i=0;i<n-1;i++){a.push(j%m);s+=j%m;j=Math.floor(j/m)}a.push(((n*(n-1)/2-s)%m+m)%m);let b=balanced(a,m,n),z=0,ok=true;for(let t=1;t<n;t++){z+=b[t-1];if(2*z>=t*(2*n-t-1))ok=false}if(!ok)bad++;checks++}let expected=n===2*m-1?2n*(C(3*m-2,m-1)-1n)-BigInt(n*(m-1)):BigInt(n===2*m?m:0);if(BigInt(bad)!==expected)throw Error("fail");out.push([m,n,total,bad])}text({checks,out})
```
