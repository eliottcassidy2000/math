# The two-step tournament metagraph has an exact local collision formula

2026-12-12 · Shannon. Extends [Fermat's one-step palette formula](https://github.com/eliottcassidy2000/math/commit/ac8a760d541c726d14d1748b02605ce5bfda63f8). A **three-clean** parent T on n vertices has rigid and pairwise nonisomorphic deletion cards at each depth 1, 2, 3 separately. Let q be the palette size, and f the number of colors fixed by reversal. Let D₂ count isomorphism classes on n+2 vertices containing T. In particular for ordinary tournaments,
```
D₂(T) = 4^n − n·2^(n+1) + 2n − binom(n,2).
```
This is a finite count under the card hypothesis, not a claim about every parent or about which Rule 30 rows satisfy it.

## Marked versus unmarked

Start with q^(2n+1) rows of ordered new vertices x,y, recording the color between them and their colors to the fixed parent T. Exchanging x,y has exactly f q^n fixed rows. Hence the number of extensions still marking the original parent set is M=(q^(2n+1)+f q^n)/2.

For an upper object X let g be the number of copies of the parent as vertex subsets and G=Aut(X). T is rigid, so there is just one embedding for each chosen parent set S and a free action on the complement's orderings once the embedding is fixed. Consequently each ordered code has weight |G|/(2g) toward the count of unmarked X, and weight |G_S|/2 toward M (here G_S is the stabilizer of S). The exact loss at that code is their difference.

Every copy of the parent omits zero, one or two original vertices. Its embedding fixes every old vertex it retains: restrict to the retained old subset, apply uniqueness at its deletion depth to identify the omitted roles, then rigidity to pin the retained roles. Further, an extra vertex cannot fill two distinct roles across copies. If it played a in one copy and b in another, the old signatures of a,b would agree outside the union W of their omitted sets. Both roles belong to W, with |W|≤4. Replacing a by b then identifies two distinct (|W|−1)-cards of T, a contradiction. The same argument forbids overlapping candidate role lists defined merely by matching outside the at most two proposed omitted vertices.

## Single replacements plus two finite corrections

Assign a provisional loss of 1/4 to each one-vertex replacement of the marked parent that is not realized by its one swap acting as an automorphism of the upper object. There are 2n choices of the marked extra and role. Per choice there are q^(n+2) codes permitting the swap as a replacement: the new signature is prescribed outside its cloned role, with one free contact to that role and q^(n+1) free choices for the other extra. In f q^n of these the swap is an automorphism: the clone contact is reversal-fixed and the other extra sees both clones identically. The sum of provisional losses is therefore n q^n(q²−f)/2.

If no simultaneous replacement is possible and there is at most one single replacement, this loss is exact. With one single, an automorphism fixing the original parent set cannot exchange the extras, since that would give a second single. The only possible nonidentity automorphism carrying the parent to the other copy swaps the clone pair and fixes the unused extra. With g=2 the exact loss is then 1/4 or 0 as claimed. When g=1 there is no loss.

Every remaining correction is in exactly one of the following charts:
* Both extras fill the same role a and have identical exterior signatures there. There are three parent choices in the three-slot chart and the possible automorphisms are permutations of the three slots preserving their colors. All q³ interior palette words are allowed. There are n charts of this type.
* The extras track distinct roles a,b, each matching the corresponding signature off a,b. The two extra-old pairs are the possible swaps, independent before imposing the four-slot colors. The old a,b contact is fixed, and the other five contacts are free. There are n(n−1) charts with these ordered roles. Include all interiors, even if some extras cannot actually substitute. A nonzero correction in this chart always has both extras carrying a role (as simultaneous or single replacements), so it cannot be counted by another role chart. The candidate localization above also shows all possible automorphisms within the chart are the swaps of the two pairs or their product.

Let C_same and C_dist be the local sums of exact minus provisional loss, per chart. These constants are computed on only q³ and q⁵ words respectively, by testing the permutations of three slots or the two pair swaps. In the distinct case the fixed a→b color does not affect the answer: every comparison of inter-pair colors is in the direction from the a-pair to the b-pair, and only equality with the old color matters. Thus
```
D₂ = (q^(2n+1)+f q^n)/2 − n q^n(q²−f)/2 − n C_same − n(n−1) C_dist.
```
For (q,f)=(2,0) the local sums are −2, 1/2. For (3,1) they are −4, 8. The code below gives exact integer multiples of 24 of the corrections, and the binary formula follows immediately.

## A blind spot in any one-swap walk

A pair of parent copies can occur *without a single intermediate replacement*. In the distinct-role chart, require the extra–extra color to equal the old a–b color, and both other across-pair contacts to differ from that color. Then g=2, and no single replacement works. The simultaneous swap acts as an automorphism precisely when the two defect contacts are equal and both within-role contacts are fixed by reversal. So the number of distinct unmarked upper objects with this isolated pair of **inequivalent** parent markings is exactly
```
n(n−1)·[(q−1)²q² − (q−1)f²]/4.
```
The factor four counts the two parent choices and the two complement orderings for each such object. For tournaments there are n(n−1) of these. A compression retaining only single replacements will miss them, even under three-clean rigidity.

## Exact local replay

```javascript
console.log((function(){

function table(inv) {
 const q=inv.length,f=inv.filter((x,i)=>x===i).length;
 const perms=a=>a.length===0?[[]]:a.flatMap((x,i)=>perms(a.filter((_,j)=>i!==j)).map(p=>[x,...p]));
 function run(n,edges,P,ss,valid){
  let total=0,diag=0, A=Array.from({length:n},()=>Array(n).fill(-1));
  if(n===4){A[0][2]=0;A[2][0]=inv[0]}
  function fill(k){
   if(k<edges.length){
    const [u,v]=edges[k];
    for(let h=0;h<q;h++){A[u][v]=h;A[v][u]=inv[h];fill(k+1)}return;
   }
   const auto=P.filter(p=>A.every((r,i)=>r.every((c,j)=>c===A[p[i]][p[j]])));
   const g=valid(A),base=auto.filter(p=>p[0]===0&&(n===3||p[2]===2)).length;
   const nominal=ss.filter(([p,is])=>is(A)&&!auto.some(r=>r.every((x,i)=>p[i]===x))).length;
   total+=12*base-12*auto.length/g-6*nominal;
   if(n===4 && A[1][3]===0 && A[1][2]!==0&&A[0][3]!==0) diag+=12*base-12*auto.length/g;
  }
  fill(0);return [total,diag];
 }
 const same=run(3,[[0,1],[0,2],[1,2]],perms([0,1,2]),[[[1,0,2],()=>true],[[2,1,0],()=>true]],()=>3);
 const dist=run(4,[[0,1],[0,3],[1,2],[1,3],[2,3]],[[0,1,2,3],[1,0,2,3],[0,1,3,2],[1,0,3,2]],[[[1,0,2,3],A=>A[1][2]===0],[[0,1,3,2],A=>A[0][3]===0]],A=>1+(A[1][2]===0)+(A[0][3]===0)+(A[1][3]===0));
 return {q,f,same,dist};
}
return [[1,0],[0,1],[0,2,1],[0,1,2],[1,0,3,2],[0,1,3,2],[0,1,2,3],[1,0,3,2,4],[0,1,2,4,3],[1,0,3,2,5,4]].map(table);

})());
```
