# Erdős #151: touched neighbors of an untouched center at small degree

Let a free edge be an edge in no triangle. Suppose (G) has maximum degree d, order at least floor(d²/2), and one degree-d center v incident to no free edge. Among its neighbors let at most K have degree d and meet any free edge. Then the following sufficient thresholds guarantee a safe (d+1)-set, meaning one with no ambient maximal clique of size at least two:

| K | 1 | 2 | 3 | 4 | 5 | 6 | 7 | 8 | 9 | 10 | 11 | 12 |
| :-- | --: | --: | --: | --: | --: | --: | --: | --: | --: | --: | --: | --: |
| All d at least | 10 | 12 | 14 | 16 | 19 | 21 | 23 | 25 | 27 | 29 | 32 | 34 |

These are sufficient, not necessarily sharp, and there is no cap on the number of free edges elsewhere. In particular at order 50, maximum degree 10, one touched full-degree neighbor is allowed. A touched center itself is not covered. The initial results were [one touched at d≥12](https://github.com/eliottcassidy2000/math/blob/1114d8127f9c30a1fd22786950734e89317679ac/research/erdos151_one_touched_parent_high_degree_20261214.md), [the d=11 refinement](https://github.com/eliottcassidy2000/each-problem/blob/8c701225d5857afc57f2775ddfbe8d1363480367/erdos-151/one-touched-neighbor-degree-eleven.md), and [the general large-degree criterion](https://github.com/eliottcassidy2000/math/blob/fefe719a085097160fc925798712a8e348f6135b/research/erdos151_many_touched_link_parents_20261214.md). The last theorem covers d≥ceil(5K/2)+10; the replay fills the finite interval below it.

## The clean slot must be paid by the part that uses it

Use the notation of the degree-eleven ledger: u exterior vertices, e link edges, D the link degree-deficit sum, w simple mates, A usable mates, t exceptional outsiders with at least three contacts, k ordinary outsiders. Set x=d−w and Q=min(x,D+K−w). At most Q nonsimple parents can have free crossing contacts, since the w simple parents are distinct and already have free contacts. Their nominal free capacity is U=(d−3)Q+K. The D deficient parents have capacity d−3 at most, and there are at most K full-degree parents having free crossing capacity (at most d−2 each).

Now suppose d is even and the link has its minimum e=d/2, so it is a perfect matching. When Q=x, **reduce U by two for each clean ordinary outsider**. A clean outsider uses the two endpoints of one matching edge, both nonfree; its two endpoints must be nonsimple, and distinct clean outsiders use distinct matching edges. If all nonsimple parents have crossing free contacts, subtract these nonfree slots directly. If ℓ of the nonsimple parents have none, their nominal slots already overcount by at least (d−3)ℓ. They can absorb at most ℓ of the clean outsider's charges, since the link is a matching and a clean link edge cannot repeat. Thus subtracting the full two per clean outsider is valid in either case. This is a correction to the **nonsimple** capacity, not a second subtraction from the total contact budget.

The total contact supply is L=d(d−1)−2e−D. Put S=L−2u+w. Counting minimum contacts gives t≤S, and ordinary nonclean outsiders need one extra contact; hence at least max(0,k−S+t) ordinary outsiders are clean. With the improved U, the number of double-free supports on two simple parents is at least m=u−k−w−t−U: to get this, start from u−k−A−t double-free outsiders and subtract at most U−(A−w) touching a nonsimple parent. Distinctness follows from the simple mate swap. The replay also tests the original total supply, clean edge count and free-incidence inequalities.

## Small support charts

On simple parents, the forced mate edges give triangle-freeness and the [six-cell wedge lemma](https://github.com/eliottcassidy2000/math/blob/d2bbd1281966d90aa5500741943bee7bbd6497ce/research/erdos151_no_touch_degree_nine_no_budget_20261214.md) excludes K₂,₃. A graph without these two subgraphs on w=0 through 9 vertices has at most 0,0,1,2,4,5,7,9,12,14 edges, respectively. Here are upper-bound proofs for the entries beyond four.

* Five: Mantel equality at six is K₂,₃.
* Six: a vertex of degree at least four gives at most six edges, by counting away from it (each of its nonneighbors meets at most two of its neighbors). Otherwise, eight edges require maximum degree three and total deficit two from cubic. A degree-one or degree-zero site leaves too many edges on five. At a degree-two site, both neighbors must have degree three for eight edges to be possible, and the three nonneighbors must induce a two-edge path. Each of the two neighbors must meet an independent pair in that path, necessarily both ends. Together with the original vertex, those ends make three common neighbors.
* Seven: with maximum degree at least four, counting away from a maximum-degree vertex as above gives at most nine. Otherwise ten edges give exactly one degree-two site. Its two neighbors are independent and each has two contacts in the remaining four sites, which must induce C₄. Every cycle site then has one contact to the two neighbors, and they alternate by triangle-freeness. Opposite cycle sites now have three common neighbors.
* Eight: a maximum degree k≥4 gives at most k+2(7−k)+floor((7−k)²/4)≤12. Maximum degree at most three also gives twelve.
* Nine: with maximum degree at least five the same argument gives at most 13, and maximum degree at most three gives at most 13. At degree four let B be the four sites outside the closed neighborhood of that vertex. If B has at most two edges, the count gives at most 14. If it is C₄, the attachments of all four B sites into the maximum vertex's neighbors are pairwise disjoint: adjacent sites cannot share one, and opposite sites already have two common neighbors. If B has three edges it is a path or star. Fifteen edges in the entire graph would require every B site to attach to two neighbors of the maximum vertex. Two adjacent B sites then use complementary pairs, so along any two-edge path the ends use the same pair. That pair of neighbors has three common neighbors, including the original maximum vertex. Contradiction.

In every order, use also the codegree upper bound: a nonedge has at most two common neighbors, and an edge none. This gives sum binom(degree,2)≤w(w−1)−2m for a support graph with m edges. The [global wedge-degree moment](https://github.com/eliottcassidy2000/math/blob/b91d41e563d48d1e58ff82cf6cac0fd53ea59de0/research/erdos151_global_wedge_degree_moments_marked_centers_20261214.md) gives sum binom(degree,2)+2m≤(d−1)w. Balancing the degree sum supplies the lower bound for both tests. If there are more than m supports, discard the extras; all the assertions still apply to the subchart.

The smallest new case illustrates the use of both corrections. The all-simple residual at d=10 would need 25 supports, impossible by the codegree bound. The other residuals have w=7, a perfect matching link and one ordinary outsider forced to be clean. The older cap only gave nine simple supports. Charging both ends of its clean matching edge pushes this to eleven, whereas seven simple sites allow at most nine.

The archive bridge is the distinction between [reciprocal load ledgers](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/reciprocal-exterior-budgets/README.md) and the local endpoint injection: the total contact bound does not imply that each contact was charged to the correct part. The clean matching edge identifies both recipients of the lost capacity.

## Exact finite replay

All 56 degree/budget pairs below the existing large-degree theorem have zero surviving rows. The center itself remains untouched throughout.

```js

const small=[0,0,1,2,4,5,7,9,12,14];
function wedges(w,s){
 if(!w)return s?Infinity:0;
 const q=Math.floor(s/w),r=s%w;
 return w*q*(q-1)/2+r*q;
}
function worstRows(d,K){
 const result=[], u0=Math.floor(d*d/2)-d-1,e0=Math.ceil(d/2);
 for(let i=0;2*i<=2+K;i++)for(let j=0;2*(i+j)<=2+K;j++)
 for(let w=0;w<=d;w++)for(let D=Math.max(0,w-K);D<=w+2-2*(i+j);D++){
  const u=u0+i,e=e0+j,x=d-w,L=d*(d-1)-2*e-D,S=L-2*u+w;
  const C=Math.min(e-Math.ceil(w/2),x*(x-1)/2);
  for(let t=0;t<=S;t++)for(let k=0;k<=Math.min(S-t+C,u-w-t);k++)
  for(let A=w;A<=Math.min(d,D+K,u-k-t);A++){
   const h=2*(u-k)-A-t;
   if(h>L-2*k||h>(d-3)*Math.min(d,D+K)+K)continue;
   const Q=Math.min(x,D+K-w);
   let U=(d-3)*Q+K;
   if(d%2===0&&j===0&&Q===x)U-=2*Math.max(0,k-S+t);
   const m=Math.max(0,u-k-w-t-U);
   if(m>(small[w]??Math.floor(w*w/4)))continue;
   const W=wedges(w,2*m);
   if(W> w*(w-1)-2*m||W+2*m>(d-1)*w)continue;
   result.push([i,j,w,D,t,k,A,m]);
  }
 }
 return result;
}
const table=[10,12,14,16,19,21,23,25,27,29,32,34];
let checks=0;
for(let K=1;K<=table.length;K++)
 for(let d=table[K-1];d<Math.ceil(5*K/2)+10;d++){
   const bad=worstRows(d,K);
   if(bad.length)throw Error(JSON.stringify({d,K,bad}));
   checks++;
 }
if(checks!==56)throw Error("Unexpected count "+checks);

```
