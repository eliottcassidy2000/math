# Circular rainbow trade component sizes are Eulerian near the connectivity cutoff

Identify rainbow progression packings only by translation, so a state is a circular order of the named step exponents. The [cost of swapping two adjacent steps](https://github.com/eliottcassidy2000/math/blob/7bbba9d415ad11af52d10bfa9a0620d60f96d236/research/tournament-mersenne-adjacent-swap-exact-repair-distance.md) is 2^e−1 replacements, where e is the even cyclic gap. The [concurrent circular trade proof](https://github.com/eliottcassidy2000/math/blob/4c2661c101c5b24b1808ffd73ee9ac8ae9dda645/research/tournament-mersenne-rainbow-affine-census-and-trade-connectivity.md) gives the same sharp connectivity cutoff and the orientation class invariant. Here are the **component sizes**, an all-cap small-clock replay, and a general connectivity criterion for arbitrary forbidden pair lists.

## Component sizes at the last disconnected cap

The largest cost is 2^(m−1)−1 for neighboring exponents. When only that cost is forbidden, the forbidden graph is the exponent m-cycle. Orient each edge from earlier to later in any linear representative of the circular order. Allowed interior swaps preserve the orientation; rotating the representative flips a source into a sink or vice versa. Linear extensions of any given acyclic orientation are connected by swapping adjacent incomparable tokens (move the desired first token forward and induct). Any source can thus be made first and rotated. It follows that two states communicate exactly when their orientations differ by source/sink reversals.

For the cycle these reversals exchange adjacent unequal signs of the orientation word, so the complete invariant is the clockwise count w∈{1,…,m−1}. To count states of weight w, normalize the first token to 0. The edge 0→1 agrees and m−1→0 disagrees; all others count ascents in the permutation of the positions of exponents 1,…,m−1. Thus the size is the **Eulerian number at order m−1 and ascent count w−1**. At m=5 the four components have sizes 1,11,11,1; at m=9 the sizes are 1,247,4293,15619,15619,4293,247,1. Doubling preserves w; reflection pairs w with m−w, so there are (m−1)/2 components on the affine quotient at this cap. Affine class counts for individual states are separate from this question.

This circular model permits swaps across the normalization point and renormalizes by translation afterward. In the [physically rooted model](https://github.com/eliottcassidy2000/math/blob/baec57f6b0e64273579d4e415bf06741d792d508/research/tournament-mersenne-cheapest-rooted-trade-components.md), step one is fixed and never swapped. For the cheapest three-for-three moves the rooted counts are 8,258,14,664 at m=5,7,9; the circular counts are **4,174,11,016**. The small circular all-cap counts are:

| m | cap 3 | cap 15 | cap 63 | cap 255 |
|---:|---:|---:|---:|---:|
| 5 | 4 | 1 | 1 | 1 |
| 7 | 174 | 6 | 1 | 1 |
| 9 | 11016 | 1644 | 8 | 1 |

## General forest criterion

On any fixed token set with an arbitrary forbidden-pair graph, the circular trade graph is connected **if and only if the forbidden graph is a forest**. The acyclic-orientation correspondence above applies without circulant structure. If the forbidden graph has a simple cycle, its clockwise count is invariant under source/sink reversals and can vary (order the cycle vertices along or against its traversal). Conversely remove a leaf and use induction to connect the restrictions of any two orientations on the smaller forest. A reversal at its neighbor can be simulated in the larger graph: reverse the leaf first if the leaf edge obstructs the neighbor's being a source or sink. At the end, flip the leaf if necessary. Isolated vertices cause no obstruction. In particular the Mersenne graph is disconnected whenever its most expensive pairs remain forbidden, and connected with all pairs permitted.

This is a locality restriction on sequences of swaps, not a lower bound on arbitrary progression trades or a tournament isomorphism classification.

## Exact circular replay

```js
function replay(m,limit){
 const order=[],idx=new Map();function grow(a){if(a.length===m){idx.set(a.join(),order.length);order.push(a);return;}for(let i=1;i<m;i++)if(!a.includes(i))grow([...a,i]);}grow([0]);const seen=new Uint8Array(order.length),out=[];
 for(let j=0;j<order.length;j++)if(!seen[j]){let queue=[j];seen[j]=1;for(let h=0;h<queue.length;h++){
  const a=order[queue[h]];
  for(let i=0;i<m;i++){
   const k=(i+1)%m,u=(m+a[i]-a[k])%m;if((u%2?m-u:u)>limit)continue;
   const b=[...a];[b[i],b[k]]=[b[k],b[i]];const z=b.indexOf(0);const v=idx.get(b.slice(z).concat(b.slice(0,z)).join());
   if(!seen[v]){seen[v]=1;queue.push(v);}
  }
 }
 const p=order[j].map((_,i)=>order[j].indexOf(i)),w=p.reduce((s,x,i)=>s+ +(x<p[(i+1)%m]),0);
 out.push([w,queue.length]);
 }
 return out.sort((a,b)=>a[0]-b[0]);
}
for(const m of [5,7,9]){
 const q=[];
 for(let e=2;e<m;e+=2)q.push([2**e-1,replay(m,e).length]);
 console.log(m,q,replay(m,m-3));
}
```

## All-length count at the cheapest nonzero cap

For any cap the forbidden-orientation correspondence identifies the circular component count with T_D(1,0), by the [acyclic orientation source-to-sink enumeration in Macauley–Mortveit](https://arxiv.org/pdf/0909.1723#page=4). For connected D, this is the absolute coefficient of q in its chromatic polynomial. This supplies a literal graph-dynamical-systems update-order dictionary: based linear-extension classes and cyclic source-to-sink classes correspond to distinct questions.

At cap 3 and odd m≥5, the *allowed* pairs are the step-two cycle C_m and D is its complement. Its independent sets have size at most two. A proper coloring is a matching of k edges of the allowed cycle, plus m−2k singleton color classes, followed by (q)_(m−k) choices of distinct colors. Hence the exact number of cheapest circular components is
```
 K_m = Σ_(0≤k≤floor(m/2)) (-1)^k [m/(m−k)] C(m−k,k) (m−k−1)! .
```
Here [m/(m−k)]C(m−k,k) is the number of k-edge matchings on C_m (choose the k gaps of positive length between selected edges, then quotient the marked edge choice). It gives 4, 174, 11,016 at m=5,7,9. The count on the actual offset board is a different question; see the [physical translation holonomy](https://github.com/eliottcassidy2000/math/blob/f18a2fa7525698db5e82b69ead2624a1882401c5/research/littlewood-mersenne-unmarked-seam-holonomy.md).

Moreover
```
 K_m/(m−1)! = e^(−1) (1−2/m+O(m^(−2))).
```
For fixed k the unsigned normalized summand is k!⁻¹ times 1−k(k−2)/m+O((k⁴+k³)/m²). This follows by expanding the numerator product m∏_(j=k+1)^(2k−1)(m−j) and denominator ∏_(j=1)^k(m−j); the estimate is uniform for k≤m^(1/4). For larger k the same ratio is at most 2/k! by termwise comparison, giving a negligible tail. Sum the first correction using Σ(-1)^k k(k−2)/k!=2/e. The limiting 1/e therefore agrees with the [pinned succession calculation](https://github.com/eliottcassidy2000/math/blob/be2137f6188887a17b5167cbbee33efbee29c424/research/riemann-mersenne-marked-swap-metric-and-components.md), but the finite component counts differ.

## First-order asymptotic at every fixed cap

Fix r≥1 and permit even gaps up to 2r (replacement cap 2^(2r)−1), letting odd m grow. Multiplying the exponent labels by the inverse of 2 modulo m makes the allowed graph the r-th power of C_m. The normalized number K_(m,r)/(m−1)! of **circular** components has the expansion
```
 K_(m,r)/(m−1)! = e^(−r) [1 − r(r+1)/m + O_r(m^(−2))].
```
In particular the first finite-size correction detects triangles in the allowed graph; replacing it by an independent-pair model would get the wrong constant for r≥2.

For m>3r the allowed graph has rm edges, degree 2r and τ m triangles with τ=C(r,2): choose the clockwise first point of the short arc and the two following positions within r steps. Its cliques lie in a short arc (relative to one point, extreme offsets in [−r,r] must be within r) and have at most r+1 vertices. The forbidden graph is connected for all sufficiently large m, since its degree m−1−2r is >m/2−1. Colorings of the forbidden graph partition into cliques of the allowed graph. A clique partition with k fewer blocks than vertices contributes (-1)^k(m−k−1)! to the degree-one coefficient with the common overall sign removed.

For k two-vertex cliques and no larger clique, draw k ordered allowed edges independently. A given pair of slots collide in vertices with probability (4r−1)/(rm), including the same edge. Two distinct collision events have probability O_r(m^(−2)), also when they share an edge slot (condition on that slot). Inclusion–exclusion to first order and division by k! give
```
 (rm)^k/k! [1 − C(k,2)(4r−1)/(rm) + O_r(k^4/m²)].
```
The normalized falling-factorial coefficient contributes m^(−k)[1+k(k+1)/(2m)+O((k^4+k^3)/m²)] for k≤m^(1/4). With alternating signs the two first-order terms sum to −(3r²+r)e^(−r)/(2m).

One three-vertex clique with k disjoint pairs contributes τ e^(−r)/m to first order: choose one of τm triangles and k disjoint edges away from it in (rm)^k/k![1+O_r((k+1)^2/m)] ways per triangle. The correction in the factorial now starts at m^(−k−2), and the sign is (-1)^(k+2). Since τ=r(r−1)/2 the two terms combine to the displayed coefficient.

For the remainder, let a_s count s-vertex cliques, s≥2, and k=Σ(s−1)a_s. There are O_r(m) available cliques of each fixed size, and m−k≥m/(r+1). So the absolute normalized contribution of this type is bounded by ∏ B_r^(a_s) m^(-(s−2)a_s)/a_s! for a constant B_r. Summing types with Σ(s−2)a_s≥2 therefore costs O_r(m^(−2)). For the pair-only and one-triangle types this same bound makes the tail with k>m^(1/4) smaller than every power of 1/m. This also identifies what the expansion does not count: physical translations, affine quotient states, or shortest weighted repair paths.
