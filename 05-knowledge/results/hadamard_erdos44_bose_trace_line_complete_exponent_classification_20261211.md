# The complete constant-trace Bose exponent dictionary

December 11, 2026. The binary and odd-prime towers come from the only nontrivial mechanisms of their type. The result classifies polynomial identities for a whole trace line, not accidental finite Bose embeddings, and it is not a solution to Erdős #44 for arbitrary prescribed sets.

Let P_k(z)=(z^k−1)/(z−1) with P_0=0. For u∉F_q and u^q=τ−u, the mark u^k lies on the affine Bose line through 1,u exactly when P_k(u)∈F_q, i.e. when P_k(u)=P_k(τ−u). The complete list of identities with k>1, over an algebraic closure, is:

| characteristic | trace τ | possible exponents |
|---|---:|---|
| odd p | 2 | p,p²,p³,… |
| odd p≠3 | −1 | exactly 3 |
| 2 | 1 | 3,7,15,31,… |
| all other nonidentity affine reflections | — | none |

The involution in characteristic two at τ=0 is the identity and does not yield u∉F_q. Any nonaffine Möbius involution has a finite pole, so composing a nonconstant polynomial P_k with it cannot leave the polynomial unchanged. Thus no additional polynomial identities occur from nonaffine Möbius marks.

## The root-derivative test

In odd characteristic, reflection invariance forces k odd. If p divides k, write k=p^s d with p∤d. The root z=1 of P_k has multiplicity p^s−1; all other roots have multiplicity p^s. It is the unique root of the former multiplicity, so reflection must fix 1 and τ=2. At τ=2 write z=1+x. The condition is (1+x)^k+(1−x)^k=2. By Lucas, if any digit of k is at least two then the even lower index 2p^i survives; if two digits are positive then p^i+p^j survives. A single digit equal to one is precisely a power of p, and those do work.

If p∤k, all k−1 roots of P_k are simple k-th roots of unity other than 1. At a root r,
    P'_k(r)=k/[r(r−1)].
For the paired root r'=τ−r, differentiating the identity gives P'_k(r')=−P'_k(r), so
    r(r−1)+(τ−r)(τ−r−1)=0.
This is a quadratic with leading coefficient 2. It must contain all k−1 roots, hence k≤3. The k=3 polynomial is z²+z+1, with trace −1; in characteristic 3 that is already the p-power case.

In characteristic two, translation by nonzero τ and comparison of the second-leading coefficient force k odd. Derivatives of the paired simple roots now agree, so the same root formula immediately gives τ²−τ=0 and τ=1. The identity becomes (z+1)^(k+1)−z^(k+1)=1, which by Lucas is exactly k+1 a power of two. In particular the single cubic at odd trace −1 is not the start of another tower.

## An elementary primitive-power sieve on either trace line

Fix a dilation d≥1, let M=q²−1, g=gcd(d,M), and h=M/g. For any nontrivial multiplicative character χ of F_(q²), the sum of χ on a nonzero trace-τ line has magnitude at most √q. Indeed project onto the specified trace by additive characters of F_q. The zero-frequency term vanishes. At each nonzero frequency the lifted Gauss sum has magnitude q and its dependence on the frequency is the inverse character of χ restricted to F_q*. The remaining q-denominator leaves a Gauss sum on F_q of magnitude √q (or magnitude one if that restriction is trivial). This uses no nontrivial curve estimate.

Apply Möbius inversion over the subgroups of the cyclic group F_(q²)* for exact order h. Each subgroup indicator is an average of characters, so the number on the trace line is
    q φ(h)/M + O(√q τ(h)).
It is positive for large q, uniformly also if d≤q^(1/2−ε). Every u of order h has a primitive d-th root: solve the exponent congruence modulo h, then use CRT to make the exponent avoid the primes of M not dividing h. For large q, h>q−1 so u is not in F_q.

Thus every finite subset of {0,1,p,p²,...} for odd p, or {0,1,3,7,15,...} for p=2, and every fixed translation, nonzero dilation or reflection, fits into a q-element Bose Sidon chart of modulus q²−1 for arbitrarily large q. Taking ordinary representatives retains the given marks; at most a fixed number of unwanted old marks need deletion. The lines are genuine affine lines not through zero, since they contain 1 and u outside F_q. This yields near-optimal density for the two families.

The replay tests all traces in eight small prime fields and k≤120, including the exceptional cubic.
