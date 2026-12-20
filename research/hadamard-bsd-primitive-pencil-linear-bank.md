# A linear-size bank of primitive pencils

The [multipencil rationality note](https://github.com/eliottcassidy2000/math/blob/dd3da1deab14522d3ab9cbf25fb340deecb5cda6/research/nemenyi-bsd-weighted-multipencil-rationality-and-cubic-bound.md) uses any pair of conjugates to give a binomial-sized sufficient bank. Its own uniform-fiber observation in fact gives a linear budget, unchanged over finite fields.

Let F/k be separable of degree D, F=k(x,y), and test distinct k-rational projective directions z_i=a_i x+b_i y. Set f_i=[F:k(z_i)]. For each fixed embedding σ of F into an algebraic closure, exactly f_i−1 *other* embeddings τ agree on z_i: all fibers of the restriction map to embeddings of k(z_i) have size f_i. For this single σ, the sets of such other embeddings are disjoint as i varies, since agreement on two nonparallel pencils forces agreement on x,y. Thus
```
Σ_i(f_i−1) ≤ D−1.
```
Consequently any D distinct named directions contain a primitive pencil, and a bank of K directions has at least max(0,K−D+1) primitive pencils. If D is odd, any nonprimitive f_i is at least three, so floor((D−1)/2)+1 directions suffice. More generally replace 2 in the first bound by the smallest divisor of D greater than one. This argument counts collisions at one fixed conjugate rather than treating all unordered pairs as unrelated.

On a plane Weierstrass cubic, f_i≤3, and f_x≤2. For gcd(D,6)=1 all directions are primitive, not only prime-degree D. If 2 divides D but 3 does not, every bad direction has f_i=2. If 3 divides D but 2 does not, every bad direction has f_i=3 and the x direction is primitive. The same claims hold for a point over a finite field relative to its degree over that field, provided the reduction curve is nonsingular and the named directions remain distinct. The identity ensures at least one usable marked pencil without first knowing which one. It does not establish the needed sector mass for that pencil in Chapter 15.