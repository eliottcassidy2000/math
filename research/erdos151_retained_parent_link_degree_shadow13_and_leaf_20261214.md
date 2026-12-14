# Retain the sponsoring parent's link neighbors

**Restricted Erdős #151 theorem.** At maximum degree nine and order n≥40, suppose a degree-nine center has r free neighbors. A free edge lies in no triangle. The following upper bounds on the size B of the union of their exterior neighbor sets guarantee a ten-set containing no ambient maximal clique of size at least two:

| r | 1 | 2 | 3 | 4 | 5 | 6 | 7 | 9 |
| :-- | --: | --: | --: | --: | --: | --: | --: | --: |
| allowed B at n=40 | **0** | **7** | **13** | **18** | 21 | 25 | 27 | 29 |

For larger n add n−40. The hypotheses place no restrictions on other marks. The improved entries include the case of a leaf at any degree-nine center when n≥40, without needing a second deficit or a constraint on the other full-degree parents. Eight free neighbors are impossible. Large shadows and unrestricted #151 remain open.

## The stronger common-parent bound

Let I be the isolated vertices of the center's link, L its remaining t=9−r active vertices, and U any chosen outsiders avoiding I. Fix a parent a in L. **Keep all its neighbors in the link.** If there are more than t−deg_L(a) vertices in U adjacent to a, remove L\N_L(a) from the neighborhood and add t−deg_L(a)+1 of those outsiders. Every clique containing an inserted outsider extends by the removed vertex a: each new vertex sees a, every retained active vertex sees a, and no inserted outsider sees a retained isolate. Old cliques extend by the center. This is a safe ten-set.

Thus in a counterexample, a has at most t−deg_L(a) usable exterior contacts, not merely t as in [Hardy's common-parent cap](https://github.com/eliottcassidy2000/math/blob/eacc76a4761216cbd48dce852521c6e962eed195/research/erdos151_common_parent_shadow_improvement_20261214.md). With the ambient bound it has at most min(t,8)−deg_L(a). This is a bound on **all** usable exterior contacts, not just exact-two outsiders. For a simple parent subtract one further slot for its simple mate when counting remaining contacts. The mechanism combines the common-parent extension with the [center-retaining transversal principle](https://github.com/eliottcassidy2000/abstract-structures/blob/dbe30d0593f7b82483ccab66e82c321625cf2d81/abstract-concepts/center-retaining-transversal-blocker-toll.md): keep the sites that automatically share the extender rather than charging them as removed sites.

## Exact ledger with the sharper side caps

Use the [repeat-matching rules](https://github.com/eliottcassidy2000/each-problem/blob/940a9148bc983ab49db263f3c8a3618557cfb822/erdos-151/marked-shadow-distinct-pairs-and-repeat-matching.md) for exact-two outsiders and the [all-contact support rule](https://github.com/eliottcassidy2000/math/blob/21ac6008c7335220c75159946f144d2636a5d1cb/research/hadamard_erdos151_unmarked_center_order44_20261214.md). No exact-two link edge can have a simple endpoint, such supports cannot repeat, and their simple–simple support graph is triangle-free and K₂,₃-free. Repeated nonsimple–nonsimple supports form a matching, and no link edge repeats.

Write w for the number of simple parents, x=t−w, and a,b,c for the numbers of link edges on the simple side, across the split, and on the nonsimple side, respectively. The side allowances for exact-two incidences are at most (min(t,8)−1)w−2a−b and min(t,8)x−2c−b. Total contact supply is at most min(t,8)t−2(a+b+c). At most w outsiders have only one contact and none has zero under failure, so if u outsiders are retained and the supply is Q, at least 3u−2w−Q have exactly two contacts. The code compares these bounds using the [exact small support ceilings](https://github.com/eliottcassidy2000/math/blob/8d454b59e5608009a781de7a93c5251ee2a8a158/research/erdos151_touched_neighbors_small_degree_clean_slot_savings_20261214.md). We keep only a prescribed number of outsiders, not all of them, so increasing n merely shifts the allowed shadow.

The replay already excludes 18 usable outsiders at t=6, improving shadow eleven to twelve. At just **17** there is one residual, exactly the [previous 19-outsider residual](https://github.com/eliottcassidy2000/math/blob/faf64dba707e7159ed132d5d4c41b8ad4c17be0f/research/hadamard_erdos151_three_free_neighbors_shadow11_20261214.md): a matching link, four simple parents with four supports, two nonsimple parents x,y joined by a link edge with a representative W, and all eight mixed supports. For any simple parent r, replace x,r by W,D_xr,M_r. Only the free edge W–M_r can block: W's retained contact to y is nonfree through x, W and D_xr share x so any mutual edge is nonfree, and M_r misses D_xr. No triangle can arise inside the exchange. All four mates would then be freely joined to W, contradicting any forced free edge between the mates. This gives shadow thirteen.

At t=8 and **30** usable outsiders the lone residual has a matching link, four simple parents with four supports, all 16 mixed supports, and six nonsimple–nonsimple representatives. In the nonsimple block the link has two edges. If either has a representative W, the same W–mate swap against all four simple mates gives the contradiction. If neither does, the six representatives use just four other pairs, so some nonsimple pair xy has two representatives. For any one of those representatives D and any simple parent r, remove x,y,r and add D,D_xr,D_yr,M_r. A mixed representative D_xr has a free contact to x (otherwise replace r by D_xr and M_r, leaving its nonfree contact to x), and similarly for y. Thus D misses both mixed representatives; M_r also misses them, and their possible mutual edge is nonfree through r. The only blocker is D–M_r free. Again the four forced free edges to the mates contradict a forced mate edge. This excludes the final one-isolate, empty-shadow case.

## Replay

Rows are [link edges, simple parents, simple/simple link edges, mixed link edges, nonsimple link edges, simple supports, mixed supports, upper bound on nonsimple representatives, demand]. An empty row set is a sufficient exclusion, not a sharp shadow threshold.

```js


const C=n=>n*(n-1)/2, U=[0,0,1,2,4,5,7,9,12,14];
function residual(t,u,loss=0){
 const R=[];
 for(let e=Math.ceil(t/2);e<=C(t);e++)for(let w=0;w<=Math.min(t,u);w++){
  const x=t-w,L=Math.min(t*t,8*t-loss)-2*e,T=Math.max(0,3*u-2*w-L);
  if(L<2*u-w)continue;
  for(let a=0;a<=Math.min(e,C(w));a++)for(let b=0;b<=Math.min(e-a,w*x);b++){
   const c=e-a-b;
   if(c>C(x)||2*a+b<w||2*c+b<x)continue;
   const S=Math.min((t-1)*w-2*a-b,7*w-2*a-b),X=Math.min(t*x-2*c-b,8*x-2*c-b);
   for(let h=0;h<=Math.min(U[w],C(w)-a,Math.floor(S/2));h++)
    for(let q=0;q<=Math.min(w*x-b,S-2*h,X);q++){
    const g=Math.min(C(x)+Math.min(Math.floor(x/2),C(x)-c),Math.floor((X-q)/2));
    if(h+q+g>=T)R.push([e,w,a,b,c,h,q,g,T]);
   }
  }
 }
 return R;
}



const R=[[2,3],[3,5],[4,9],[5,12],[6,18],[7,23]];
for(const [t,u] of R)if(residual(t,u).length)throw Error(JSON.stringify({t,u,r:residual(t,u)}));
if(JSON.stringify(residual(6,17))!=="[[3,4,2,0,1,4,8,1,13]]")throw Error("three-isolate residual");
if(JSON.stringify(residual(8,30))!=="[[4,4,2,0,2,4,16,6,26]]")throw Error("one-isolate residual");

```
