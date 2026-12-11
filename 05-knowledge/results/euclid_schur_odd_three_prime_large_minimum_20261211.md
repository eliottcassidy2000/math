# Primary Schur injectivity on odd three-prime towers with smallest prime at least 17

In the stable winding range the primary Schur trace is injective for every circumference with radical pqr, where 17<=p<q<r are odd primes. Arbitrary exponents on these primes are allowed. This complements the even three-prime classification and uses the [two-prime block exclusion](https://github.com/eliottcassidy2000/math/commit/fa65da5f28e658462a4198884854410277f3dc20/05-knowledge/results/euclid_schur_injectivity_at_most_two_prime_factors_20261211.md) and the q-residue common-reading method introduced in the live collaboration. The odd towers with smaller first prime are not settled here.

Let n=pqrt. Split a putative alias D into classes modulo t by Phi_n(z)=Phi_(pqr)(z^t). Each class is a coefficient word of length pqr. In one such scaled block let z be primitive of order pqr, w=z^r, and choose e with re=1 mod pq. Then z/w^e is primitive of order r. The minimal polynomial over Q(w) is Phi_r (coprime conductors). Splitting the exponents again modulo r shows that the r readings
```
sum_l c_(b+r*l) * w^(l+e*b),   b=0,...,r−1,
```
are all equal to a common A in Q(w). If all A vanish in all first-level blocks, D is divisible by Phi_(pq)(z^(n/(pq))), which the two-prime block theorem excludes. It suffices to show a nonzero A is too expensive in even one block.

Choose a signed-root representation of A with minimum number m of nonzero coefficients in its length-pq word; the actual readings guarantee one exists. Every one of the r slices needs at least m sites in arithmetic progression of spacing tr in the original frequency coordinates. Put J=floor(m²/4); their total occupation cost is at least t r² J. The global budget n gives J<=pq/r<p, and in particular m<p.

Any other representation differs from this one by a nonzero two-prime cyclotomic relation, which needs at least p nonzero coefficients. To see this even for difference coefficients of size two, the CRT matrix is u_i+v_j. If one vector is constant, it contains a full prime cycle of length p or q. Otherwise two different rows differ by a nonzero constant in every column, hence between them have at least q nonzero entries. It follows that a distinct representation has at least p−m occupied sites. Write K=floor((p−m)²/4). A slice using a different representation costs at least tr K.

The simple inequality
```
J+K >= (m²+(p−m)²)/4 − 2 >= p²/8 − 2 > 2p
```
holds for p>=17. If at least half of the r slices used different representations, their total cost would exceed t r² p > p q r t, since K>J and q<r. Thus more than r/2 of the slices use the same minimum representation after rotating back to the common reading A.

Choose one nonzero phase j of that representation. For every matching slice b the corresponding physical exponent in the scaled block satisfies b+r*l = r*j mod pq, because l+e*b=j mod pq. These are more than r/2 **different** occupied sites in one residue class mod pq. They alone cost at least t p q floor(L²/4) where L>r/2 is their number. As r>=23, floor(L²/4)>r; this again exceeds the global budget. Contradiction. The result concerns the cyclic finite Schur observable, not ordinary Collatz or raw Rule 30 trajectories.
