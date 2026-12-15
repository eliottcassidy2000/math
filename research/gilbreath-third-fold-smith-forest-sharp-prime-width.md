# Third-fold Gilbreath ties are a weighted interval forest

Builds on the [saturated wheel criterion](https://github.com/eliottcassidy2000/math/blob/416d306837b54d5668725212a6eed26c4bf77840/research/gilbreath_signed_chambers_saturated_wheel_and_conditional_prime_lift.md) and the archived [determinantal-divisor approach](https://github.com/eliottcassidy2000/math/blob/087161d74a0471d280602350d45eb3262255c593/04-computation/confluent_consecutive_hasse_observer_thm4010_independent_audit.py). Here a chamber specifies every sign, including ties, through the indicated fold; assume it has a positive real half-gap witness. We classify the integral equality rows, not the later strict signs or the prime-2 wall.

**Results.** Through two folds there is no hidden Smith torsion. Through three folds all nonunit Smith factors are read off a signed weighted forest. For any prime p, the minimum number of half-gaps that can hide p-torsion is exactly 2p+3. Every finite abelian torsion group occurs at this depth. The first possible width, seven half-gaps at p=2, is attained by an actual consecutive-prime chamber.

## Reduction

Let h have m entries. Write x_i = s_i(h_(i+1)−h_i) for the first folded magnitudes, with sign s_i fixed by the chamber and either choice allowed at ties. These x, with h_0, form unimodular coordinates. Write x_(i+1)−x_i=t_i z_i similarly for the second fold, with x_0 and the z again integral coordinates. The first-fold tie rows are x_i=0 and the second-fold tie rows are z_i=0. A third-fold tie identifies adjacent z_i,z_(i+1). Contract each maximal equal run imposed by those ties, and eliminate zero components via unit pivots. The surviving columns are disjoint index intervals I of z, each with strict positive magnitude v_I in the chamber.

If there are first-fold ties, eliminate x_0 using the first such tie, then telescope successive tie equations. Between consecutive x-zero indices a,b the remaining row has coefficient sum_(i in [a,b) ∩ I) t_i in column I. Delete zero rows and columns as desired. If no first-fold ties, no such rows occur. All reductions used integral basis operations and unit pivots. Through two folds column intervals are singletons, each nonzero row has a unit and disjoint support from the other rows. Thus the entire equality matrix is saturated through two folds.

The row intervals [a,b) are also disjoint. Their support graph with the column intervals is a forest: in any supposed cycle, take the interval with earliest right endpoint. Its two neighbors in the cycle would both intersect it and extend at least that far, so intersect one another, contrary to disjointness on their side. Deleting zero weights does not create a cycle. Any nonzero square minor is the signed product over its unique perfect matching, since two distinct matchings would have an alternating cycle. Conversely any matching gives such a nonzero minor on its endpoints. Consequently the p-valuation of the kth determinantal divisor is the minimum sum of v_p(|w_e|) over k-edge matchings. Successive differences give the Smith exponents. This is an exact matching computation, not just a determinant bound.

## Sharp width

Every nonempty row has at least two nonzero edges because its weighted sum of positive magnitudes is zero. Thus the forest has a full row matching: for any nonempty set of r rows its induced graph with its neighbors has at least 2r edges, and a forest with r+s vertices has at most r+s−1 edges. The rational row rank is therefore full. If rank drops mod p, Hall gives a deficient set of r rows after deleting p-divisible edges. Within that set at least two edges were deleted: the kept forest has at most 2r−2 edges (also true if r=1). Each deleted edge consumes at least p slots of z; each other nonzero edge consumes at least one, with no double counting. For r≥2 the total is at least 2p+2 slots. For r=1 fewer than 2p slots are impossible. At exactly 2p slots there must be two directly adjacent runs of p slots with opposite signs in their sums. The row forces their positive magnitudes equal, so the strict chamber would have contracted them into one run. Hence in all cases m−2≥2p+1.

For any d≥2, make x a tent from 0 up to d in unit steps, pause at d for one step, then descend to 0 in unit steps. Integrate the nonnegative x once starting from h_0=1. The two nonzero runs of the second fold are separated by its middle zero. The only nonunit row after elimination is (d,−d), with Smith factor d. This uses 2d+3 half-gaps and proves sharpness for p. Concatenating tents with a zero pause between their bases gives independent rows (d_i,−d_i) in disjoint column blocks, realizing any direct sum of cyclic torsion. The pause at the top is essential: without it the two unit-magnitude runs merge. A wheel witness for p|d can use modulus p^(v_p(d)+1): take z-run labels (p,0), set the separator to zero, reconstruct the first tie at x_0=0 and take h_0=0. Every h is then divisible by p and a first-prime label of 1 avoids p (and can be chosen odd), yet the divided tie still rejects this residue vector.

## Actual-prime witness and replay

The consecutive primes 3896317, 3896323, 3896329, 3896339, 3896341, 3896351, 3896357, 3896363 have half-gaps (3,3,5,1,5,3,3). Their first magnitudes are (0,2,4,4,2,0), so the weighted row is exactly (2,−2). The trial-division replay below verifies the consecutive packet; this is a width theorem, not a claim of the earliest starting prime. With half-gap residues (0,0,1,1,1,1,1) mod 2, the inherited signed coordinate changes give z run labels (1,0) and the separator 0. Every raw equality and every prime-label mod-4 unit test passes for an odd first label, but the divided row (1,−1) rejects. The residue word is deliberately an alias, not another prime packet. No Dickson input is used for this occurrence.

```js
const prime=n=>n>=2&&(()=>{for(let d=2;d*d<=n;d++)if(n%d===0)return false;return true})();
const pp=[];for(let n=3896317;n<=3896363;n++)if(prime(n))pp.push(n);
if(pp.join()!=[3896317,3896323,3896329,3896339,3896341,3896351,3896357,3896363].join())throw Error("packet");
const diff=a=>a.slice(1).map((v,i)=>Math.abs(v-a[i]));
const h=pp.slice(1).map((v,i)=>(v-pp[i])/2);
if(diff(h).join()!="0,2,4,4,2,0"||diff(diff(h)).join()!="2,2,0,2,2")throw Error("folds");
for(let d=2;d<=100;d++){
  const x=[0];for(let i=1;i<=d;i++)x.push(i);for(let i=d;i>=0;i--)x.push(i);
  const h=[1];for(const v of x)h.push(h.at(-1)+v);
  const z=diff(diff(h));
  if(h.length!==2*d+3||z.join()!=[...Array(d).fill(1),0,...Array(d).fill(1)].join())throw Error("tent");
}
```
