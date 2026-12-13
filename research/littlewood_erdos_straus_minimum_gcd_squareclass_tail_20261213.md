# The least gcd in a fixed Erdős–Straus slice has a squareclass tail

Fix m≡3 mod 4, m>1, and x=(p+m)/4 for primes p≡1 mod 4. Condition on one fixed reduced p-residue modulo m. Let D_m(p) be the least common gcd of the three denominators among completions of this x in a chosen type (set it to infinity if none exists). The [unitary-corner criterion and density-one converse](https://github.com/eliottcassidy2000/math/commit/c7ea4b39699a68d5fd3fb6223f779d0800acda68) give an exact limiting distribution, and its tail has a simple geometric constant.

Write G=(Z/mZ)^*/((Z/mZ)^*)², a binary vector space, and let the target v be [p] for type I and [−1] for type II. If v=0, the limiting gcd is 1 almost surely. For v≠0 define the limit over primes first, at fixed B. Then as B→∞,
```
lim_(X→∞) Prob_{p≤X in the specified class}( D_m(p)>B )
   ~ ( Σ_{hyperplanes L⊂G with v∉L} c_L ) / sqrt(log B),
```
where
```
c_L = lim_(z→∞) sqrt(log z)
      · Π_{ell≤z prime, ell∤m, [ell]∉L} (1−rho_ell),
rho_2=1/2,    rho_ell=1/(ell−1) for odd ell∤m.
```
All constants are positive; [Williams's Mertens theorem in arithmetic progressions](https://doi.org/10.1016/0022-314X(74)90032-8) proves their existence, since the outside of a hyperplane accounts for half of the reduced classes and the correction from 1/ell to rho_ell is absolutely summable. These are limits in the stated order, not a uniform count for B growing with X.

## Exact finite-cutoff law

Only finitely many D≤B can matter, so the density-one corner converse for each such D gives equality in limiting probability between D_m(p)≤B and the event that x has a divisor ≤B of squareclass v. A least such divisor may be taken squarefree: remove squares without changing its class. Thus for the limit one needs only the inclusion status of primes ell≤B not dividing m. Those statuses are independent Bernoulli variables of means rho_ell. For odd ell this is CRT and the prime number theorem in fixed progressions applied to p≡−m mod ell. For 2 the condition 2|x selects one of the two lifted classes modulo 8. Conditioning on p mod m does not change these probabilities. In particular at m=3 the nontrivial-target minimum is exactly the first included prime ell≡2 mod 3. Type II always has that target; type I has it in the p≡2 mod 3 progression.

## Why hyperplanes give the exact leading constant

Write E_L(z) for the event that every included prime up to z has its squareclass inside L. For a hyperplane omitting v, E_L(B) precludes every divisor ≤B of class v. This gives a lower bound by the union of such events. Distinct hyperplanes intersect in codimension two, so their pairwise intersections have probability O_m((log B)^(−3/4)): the excluded classes form three quarters of the reduced residues. Inclusion–exclusion gives the claimed leading lower bound.

For the reverse, let r=dim G, Z=exp((log B)^(4/5)), and let W be the span of included primes ≤Z^(1/r). If W contains v, at most r primes already produce a divisor ≤Z of class v. If W is a hyperplane missing v, any included prime ell≤B/Z outside W also suffices: combine it with at most r−1 selected primes from W, of product at most Z, to land in v. Hence failure implies E_W(B/Z). If W has codimension at least two, it lies in one of finitely many codimension-two subspaces. Applying the same Mertens product at Z^(1/r) bounds this event by O_m((log B)^(−3/5))=o((log B)^(−1/2)); for r=1 the codimension-two case is absent. Finally log(B/Z)~log B, so the upper union has the identical leading constant.

The limiting minimum is finite almost surely but has **no finite positive moment** whenever the target is nontrivial. The arithmetic reasons are different: local solvability by unitary corners gives the limiting law, while a hyperplane with no small prime outside it controls the heavy tail. This does not decide the behavior of exceptional primes or the full Erdős–Straus conjecture.
