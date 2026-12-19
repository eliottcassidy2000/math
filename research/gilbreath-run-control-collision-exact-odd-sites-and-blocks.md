# Odd sites and odd blocks price an exact collision of cap-two controls

The [Pascal divisibility test](https://github.com/eliottcassidy2000/math/blob/7a4870590e84e764a1e9c19cad00986aefc88e7c/research/gauss-gilbreath-run-control-collision-pascal-divisibility.md) says that two distinct even-run starts share exactly t successive control bits, then split, iff the nonzero intervening parity polynomial P has (1+x)-valuation exactly t in F₂[x]. Let D be its maximum allowed degree, equal to the run-start separation minus two.

**Exact costs.** A collision of exactly t steps needs at least 2^popcount(t) odd sites and at least 2^(popcount(t+1)−1) distinct odd blocks between the two starts. Both minima are simultaneously attained. They cannot be improved by adding space. For any prescribed separation D+2≥t+2, use P=x^(D−t)(1+x)^t: its leading coefficient makes the second endpoint an actual run start, its unit monomial does not affect the valuation, and zeros before the first odd coefficient simply extend the first run.

For comparison, to tie for *at least* t, with unspecified eventual split, the exact minimum number of odd sites at that separation is
```
min_{t≤j≤D} 2^popcount(j);
```
the analogous block minimum takes min_{t≤j≤D} of 2^(popcount(j+1)−1) and need not be attained by the same j. For example, exactly three common controls needs four odd sites, but at least three can use two if there is space to share four controls. This is a parity tape claim, not a guarantee of matching consecutive primes.

## Hamming weight at a fixed valuation

We prove that every nonzero binary polynomial of exact valuation t has at least 2^popcount(t) nonzero coefficients. Embed its coefficient vector in a dyadic length 2m. Expand in the basis (1+x)^j ordered by j. Because (1+x)^m=1+x^m, separating the lower and upper basis indices writes the vector as (u+v,v), with u from indices below m and v from the upper indices after subtracting m. If t<m, u has valuation t, and wt(u+v)+wt(v)≥wt(u), so induction applies in length m. If t≥m, u=0 and the weight is 2 wt(v), where v has valuation t−m. This has the advertised weight because subtracting m clears the highest bit. The monomial in the shifted basis, (1+x)^t, attains equality by Lucas's parity identity.

Multiply P by (1+x). Each odd block creates exactly two nonzero boundary coefficients in the product (including both endpoint transitions, with implicit surrounding zeros). The new valuation is t+1, so the same theorem gives the exact block bound and proves simultaneous attainment on the binomial polynomial.

As a named consequence, *successive* even runs have a single intervening odd block. If its length is h, their common prefix has exact length 2^v₂(h)−1, since the block polynomial, up to monomial shift, is (1+x^h)/(1+x). Thus successive runs can share exactly 0,1,3,7,… controls but never exactly two, five, or six. The general minimum shows precisely how many odd blocks a missing length needs; for example t=2 needs two blocks and t=6 needs four. They may be separated by even cells even though the reports remain glued.

Exhaustive check: for degree bounds 0 through 11, transformed all 8,178 nonzero coefficient lists in the shifted basis and verified the fixed-valuation odd-site minimum. The proof and boundary-product identity cover arbitrary degrees and block counts. This distinguishes an exact split time from the looser test “still tied here,” and explicitly retains the odd blocks rather than only their total length.
