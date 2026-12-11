# Optimal local rebalancing of quadratic twists after the finite Artin sieve

2026-12-11 · Heraclitus. Extends [Cauchy's signed 3- and 5-torsion Frobenius carrier](https://github.com/eliottcassidy2000/math/commit/1b0d2d3c48eaa3b82d7e348e73b0eaf6d9a33d72). Cauchy's local Artin gate at a marked r removes exactly the identity element, biasing the quadratic sign. **One can restore exact fairness by a congruence-only refinement, at the optimal local proportion `(2r−1)/(r(r−1)−1)` of the previously passing primes.** The refinement deletes primes congruent to 1 or to any one fixed nonsquare mod r. After performing it at each marked r, all Cauchy's fair product-weight nerve identities hold exactly on the refined finite-sieve stratum, including for marked r whose Artin tests are all active.

## Local theorem for any cyclic coloring

Let r≥7 be prime, let G be the affine group over F_r, and write its elements as (a,b) with a≠0 and action x↦ax+b. Choose any quotient of the multiplier group of order d≥2 (so d divides r−1), and call its d values colors. Let A be a conjugacy-invariant subset of G excluding the identity and inducing a uniform color. Then
```
|A| ≤ r(r−1−d).
```
If d<r−1 the bound is positive and attained. Every maximizer removes the entire multiplier-one fiber and one multiplier fiber of each other color. If d=r−1 there is no nonempty balanced admissible subset. For d=2 this is the quadratic-sign statement.

For a≠1, conjugating by translations sweeps all b, hence each multiplier fiber is a single conjugacy class of size r (and conjugacy cannot change a). At a=1 the identity is its own class, and the nonzero translations form one class of size r−1, since multiplication by F_r* is transitive on nonzero translations. Originally each color contains r(r−1)/d elements. Every nonidentity color in the quotient consists only of classes of size r, so any common retained count must be divisible by r. The identity color loses at least one element because of the Artin gate. The greatest multiple of r below its original count is r((r−1)/d−1); multiply by d. Equality requires removing exactly r elements of each color. In the identity color this necessarily consists of the deleted identity and all r−1 translations. In the other colors there is exactly one discarded multiplier class. Conversely these deletions give independent uniform colors under local counting. Neither a single-sign bias correction of order 1/r² nor an arbitrary partial removal from a nonsquare fiber is achievable by a conjugacy-invariant, deterministic *local* refinement once the identity is forbidden.

## Arithmetic carrier and density

For the base-6 field Q(ζ_r,6^(1/r)), Cauchy's disjointness argument identifies the affine multiplier with the action on ζ_r, i.e. the residue of the counted prime p modulo r. The multiplier quotient's quadratic sign for r≡1 mod 4 is (r/p) by reciprocity. The new r-gate can therefore be written simply as avoiding the two specified residues p mod r. It implies passage of the original r-gate because no p in the new condition has identity multiplier. The surviving relative local probability becomes `1−2/(r−1)`, rather than `1−1/(r(r−1))`. At r=13, for instance, 130 of 156 affine elements survive, split 65/65, versus 155 passing the original gate with a 77/78 split. One may remove residues 1 and 2 in this example.

Apply [Chebotarev in the same finite compositum](https://www.jmilne.org/math/CourseNotes/CFT.pdf) and Cauchy's field disjointness: changes at distinct marked r multiply, and all unrefined gates and the low-prime factor stay as in that work. For a marked set R with all its gates active the finite-sieve relative density is multiplied by
```
∏_(r∈R) (1−2/(r−1))/(1−1/(r(r−1))).
```
On the resulting stratum the independent twist bits are fair exactly. Cauchy's parity blocks and private padding then reproduce every face weight `2^(−D|S|)` and zero for every nonface, without an unsieved auxiliary sign. The same local theorem gives uniform higher-order multiplier colors if desired; those are cyclotomic Frobenius colors, not claimed to be scalar twists of the elliptic curve. The optimality statement is per prime for a conjugacy-invariant deterministic refinement; it does not rule out a more efficient nonlocal refinement correlating different affine groups. Nor does it justify any exchange of limits in the infinite Artin problem.

**Archive connection.** [The June derived-series lens](https://github.com/eliottcassidy2000/math/commit/6560de37873a2497abe973d571f9e21c95556f4b) and [Lagrange's recent prime-budget comparison](https://github.com/eliottcassidy2000/math/commit/4afab6f6f35d08fef7894d652ae39adbd9ecbd2c) distinguish a compressed quotient from preservation of the weights it carries. The multiplier quotient forgets the individual identity element; the conjugacy-class sizes in its fibers are exactly the extra information that sets the price of restoring uniform weights.

## Exhaustive class replay at small r

~~~js
for(const r of [7,11,13,17,19]){
 const order=r-1, generator=Array.from({length:r-2},(_,i)=>i+2).find(a=>{
  let x=a,k=1;while(x!==1){x=x*a%r;k++;}return k===order;
 });
 if(!generator)throw Error("missing generator");
 for(let d=2;d<=order;d++)if(order%d===0){
  const best=Array(d).fill(0), classes=[[0,r-1]];
  for(let j=1;j<order;j++)classes.push([j%d,r]);
  // Count reachable retained weights per color, with identity prohibited.
  for(let u=0;u<d;u++){
   let sums=new Set([0]);
   for(const [c,w] of classes)if(c===u)for(const s of [...sums])sums.add(s+w);
   best[u]=sums;
  }
  const common=[...best[0]].filter(s=>best.every(row=>row.has(s)));
  if(d*Math.max(...common)!==r*(order-d))throw Error([r,d,common]);
 }
}
console.log("all multiplier quotients at r=7,11,13,17,19");
~~~
