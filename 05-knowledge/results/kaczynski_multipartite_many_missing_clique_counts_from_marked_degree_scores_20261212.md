# Several marked degree scores replace the same number of top clique counts

2026-12-12. The [single-mark decoder](https://github.com/eliottcassidy2000/math/commit/30f35fab8d2af6cb7f8907522a1eb2216e2c0807) and [Hadamard's sharp general-r refinement](https://github.com/eliottcassidy2000/math/blob/ea6cd9a4ce0ec00b9ac99a139f0e0de4305fe9fc/05-knowledge/results/hadamard_erdos1033_600_all_part_clique_reconstruction_20261212.md) recover a missing top clique count from one marked clique-degree score. Here is a simultaneous replacement theorem; it uses cumulative counts rather than moving a single polynomial coefficient.

**Theorem.** For k positive real part sizes, pick any s distinct proper clique sizes r_1<...<r_s. The maximum degree sums at those sizes, together with the clique counts of sizes 1 through k−s, uniquely determine the sorted part sizes, including ties. In particular these s extra scores replace the largest s clique counts. With one fewer small clique count, at every strictly ordered positive list any unreported degree score can vary locally while the reported scores remain fixed, except in the vacuous case when all proper scores were already reported. This sharpness statement is in the real-weight model; the recovery statement also applies to integer graphs.

## From rank cuts to signed intervals

For a sorted list a, write L_j=sum_(i<=j) a_i. Its maximum degree sum on an r-clique is r n−L_r, because an optimal clique uses the r smallest parts. Thus for two candidate lists a,b the s marked scores and e_1 give identical block sums on the s+1 consecutive rank blocks cut by r_1,...,r_s. Put q=k−s. Newton identities give equality of ordinary power sums of orders 1,...,q from the reported clique counts e_1,...,e_q.

For a rank block I of length d define the signed step function and its primitive
```
v_I(t) = sum_(i in I) (1[a_i<=t] - 1[b_i<=t]),
F_I(t) = integral_(-infty)^t v_I(u) du.
```
Equal block sums give integral(v_I)=0, so F_I is continuous and vanishes outside the interval
```
J_I=[min(a_first,b_first),max(a_last,b_last)].
```
Two signed displacement intervals of opposite sign, from indices i<j in this block, have disjoint interiors and occur in their index order. For instance if a_i<b_i and b_j<a_j then b_i<=b_j. The other sign order uses a_i<=a_j. Therefore v_I has at most d−1 sign changes. Its first sign-run starts its primitive at zero, and its last sign-run takes it back to zero, so neither introduces a reversal of the primitive; every intermediate monotone run permits at most one. A nonzero F_I thus has at most d−2 sign changes. A singleton block and any inactive block contribute zero.

## Overlaps do not create extra sign changes

Intervals J_I have ordered left and right endpoints. Nonadjacent rank blocks cannot overlap in their interiors: if, for instance, the last a in the first block were greater than the first b in a block two or more later, all a's in an intervening block would be strictly greater than all b's of that same block, contradicting equal sums. The analogous argument exchanges the two lists.

In an overlap of adjacent blocks I,J, suppose the right endpoint of J_I comes from a and the left endpoint of J_J comes from b (the reverse case is symmetric). Every b in I is <= every t of the overlap, and every a in J is >= every t there. It follows that v_I and v_J are both nonpositive in the overlap. The tail primitive F_I is nonnegative there and the head primitive F_J is nonpositive there. Their sum is nonincreasing. At the left overlap boundary it equals F_I and at the right boundary it equals F_J. Thus there is at most one sign change across the transition. This includes zero endpoints: a monotone transition from or to zero has just the sign of the nonzero endpoint, and if both endpoints are zero the transition is identically zero. In a gap between support intervals there is also at most one transition between their sign strings.

For the full F=sum F_I, the number of sign changes is therefore at most the sum of the individual bounds over active blocks plus one per transition between them. If there is at least one active block this is at most
```
sum_active(d−2) + (#active−1) <= sum_all(d−1)−1 = q−2.
```
The case q=1 has only singleton rank blocks and is already trivial. If some block is active then F is nonzero: the first active block's nonzero section either appears alone or overlaps the next active one. To handle the latter possibility without assuming separation, use the following exact check. If F were zero identically then v=sum v_I would vanish almost everywhere. Hence the two lists have the same total counting distribution and, being sorted, are equal. Thus in the case of differing lists F is nonzero.

For every m=1,...,q, the equality of m-th power sums gives integral(t^(m−1) v(t))=0 for v=sum v_I, by integrating the individual displacement intervals. Integration by parts now gives
```
integral(t^h F(t))=0 for h=0,...,q−2.
```
But a nonzero compact continuous piecewise-linear function with at most q−2 sign changes cannot annihilate all these moments: place a simple polynomial root at each actual sign change (in the zero gap if there is one), choose its overall sign to match F, then the integral of their product is strictly positive. This proves uniqueness over all positive sorted lists, not just lists separated by common numerical cuts.

## Local sharpness with one fewer clique count

At strictly increasing weights, the gradients of e_1,...,e_j span evaluations on those weights of polynomials of degree at most j−1, by the elementary symmetric differentiation formula. A gradient of a rank-cut sum is a step vector. If a polynomial of degree at most k−s−2 plus any linear combination of s+1 distinct cut step vectors vanishes at the k weights, it is constant on each of the s+2 consecutive rank blocks determined by those cuts. Rolle gives its derivative at least k−s−2 distinct zeros inside the blocks, more than its allowed degree k−s−3. The polynomial is constant; its value is zero on the last block because all step vectors vanish there, and then all step coefficients are zero.

Consequently the map made of e_1,...,e_(q−1), the s reported cut sums, and any additional proper cut sum has full-rank square Jacobian. The inverse function theorem allows that last cut sum to change at fixed other readings. Fixed order n means this also changes the corresponding degree score; if the unreported cut is j=2 it changes the largest book. The argument works on positive strict weights near any starting strict weights, so one can arrange the whole example above Mantel by starting sufficiently close to balanced. The lone q=1 case has no unreported proper cut.

## A check that common numerical separators are not assumed

With rank blocks of size two, a=(1,4 | 4.1,5) and b=(2,3 | 3.1,6) have equal block sums but overlapping support bands. They need not have matching clique counts. In the overlap (3.1,4), both signed block derivatives have the same sign, so the combined primitive has no new oscillation there. This illustrates why simply claiming that the rank cuts separate the two lists numerically would not prove the theorem.

Archive cues: [weighted seam transport with common cuts](https://github.com/eliottcassidy2000/math/commit/ec43bb21), [norm-sign trace changes](https://github.com/eliottcassidy2000/math/commit/5a7ef057), and [analytic vanishing moments versus rotational invariance](https://github.com/eliottcassidy2000/math/commit/2dff9741). Here the decisive feature is the monotone overlap of two rank blocks, not a generic positivity claim for an inverse Jacobian.


## Finite replay for arbitrary cut masks

For all positive integer partitions into k=2,...,7 parts with total n<=20, the following checks 43,956 partition/cut instances, including 22,383 with a nonconsecutive cut mask. It is a regression check, not the uniqueness proof.

```js
let cases=0, nonconsecutive=0;
for(let k=2;k<=7;k++)for(let n=k;n<=20;n++){
  const rows=[];
  function gen(p,left,lo){
    if(p.length===k-1){if(left>=lo)rows.push([...p,left]);return;}
    for(let d=lo;d<=Math.floor(left/(k-p.length));d++)
      gen([...p,d],left-d,d);
  }
  gen([],n,1);
  for(let mask=0;mask<(1<<(k-1));mask++){
    const cuts=[];
    for(let i=1;i<k;i++)if(mask>>(i-1)&1)cuts.push(i);
    const q=k-cuts.length,seen=new Set;
    for(const p of rows){
      const e=Array(q+1).fill(0),pre=[0];e[0]=1;
      for(const v of p){
        for(let j=q;j>=1;j--)e[j]+=v*e[j-1];
        pre.push(pre.at(-1)+v);
      }
      const key=[...e.slice(1),...cuts.map(i=>pre[i])].join();
      if(seen.has(key))throw Error(JSON.stringify([k,n,cuts,p]));
      seen.add(key);cases++;
      if(cuts.some((x,i)=>i&&x>cuts[i-1]+1))nonconsecutive++;
    }
  }
}
console.log({cases,nonconsecutive});
```


## Sparse moments can replace the low clique-count run

The reconstruction only needs the common total and **any q−1 distinct positive real power-sum exponents other than 1**, not necessarily the consecutive powers 2,...,q. They replace the clique counts e_2,...,e_q. For an exponent lambda, the two integrations above imply integral(t^(lambda−2) F(t))=0; the boundary terms vanish because all part weights are positive and F has compact support inside (0,infinity).

Distinct real powers on (0,infinity) form an extended Chebyshev system. Set t=exp(u); after dividing an exponential sum by its first exponential, differentiate to remove its constant term and apply Rolle with multiplicity. Induction gives at most k−1 zeros for a nontrivial linear combination of k distinct powers. If F had j<=q−2 changes of sign, use any j+1 of the reported power kernels and choose a nonzero linear combination vanishing at those j transition points. There is such a combination by linear algebra; the zero bound makes these its only zeros, all simple. It therefore has the sign of F up to one global factor, contradicting orthogonality. This permits irregular moment ladders and gives the same uniqueness and repeated-root scope.

The local sharpness also transfers. With only q−2 of those powers, add the common total and the s+1 cut sums including the proposed extra degree reading. A gradient dependence says a linear combination of a constant and q−2 distinct powers x^(lambda−1) is constant separately on each of the s+2 rank blocks. Its derivative would have at least q−2 distinct zeros by Rolle, but the derivative has only q−2 distinct power terms and can have at most q−3 zeros unless it vanishes identically. The step coefficients then vanish as before. For q=2 the gradient combination is already constant. Thus dropping one reported power leaves the same local freedom for an unreported score.
