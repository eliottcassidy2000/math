# Fixed Galois bases give the full signed-permutation group for aligned Hall lifts

Let F/Q be a finite Galois number field with group G of order n. Assume that every local degree of F above 2 or 3 is even. Then there are infinitely many distinct fields L=F(w) of degree 2n over Q with nondegenerate marked Hall points

    r²+1=3k²,  w²=−3r⁴−3r²−1,   r,k ∈ F,

whose normal closure over Q has group (C₂)^G ⋊ G, with G acting on the sign registers by its regular permutation action. A finite set of accessible local squareclasses of w² over F may also be prescribed. If a local degree above 2 or 3 is odd, there are no lifts with r,k in F, regardless of the extension for w.

The [fixed real quadratic construction](https://github.com/eliottcassidy2000/math/blob/9a5577baddbb6efab092dbb58b6c2cef8504341b/research/hall_aligned_lifts_infinite_dihedral_over_each_admissible_real_quadratic_20261214.md) uses two opposite valuations. The new point is that marking **one** prime above a completely split rational prime makes the entire orbit of n conjugate squareclasses independent. This works also over imaginary bases and for nonabelian G.

## Proof

The conic r²−3k²=−1, whose quaternion obstruction over Q is nonzero precisely at 2 and 3, has an F-point exactly under the even-local-degree condition, by restriction of local Brauer invariants and the global norm criterion. Hence in the allowed case it is parametrizable over F. The ordinate radicand A(r)=−3r⁴−3r²−1 has simple zeros on that conic: the polynomial is separable, and no root has r²=−1, so projection to r is unramified there.

Take a sufficiently large odd rational prime p₀ splitting completely in a finite normal field containing F and all geometric branch points. Existence and infinitude of such primes follow by the elementary split-prime argument in the cited construction. The n primes of F above p₀ are permuted regularly by G. At one of these primes impose v(A)=1 by a simple branch residue and a suitable next digit. At every other prime above p₀ impose v(A)=0 by taking a finite nonbranch residue. Use weak approximation on the conic parameter to meet these conditions, any finitely many announced attainable local squareclasses, and an additional order-one condition at a prime above a new odd completely split rational prime p. Avoid finitely many degenerate parameters. The two chosen rational primes are outside the finite prescription set.

The valuation parities of the n elements σ(A) at the primes above p₀ form a permutation matrix. In particular they are independent in F*/F*². Their radicals therefore generate an extension M/F of degree 2^n. The normal closure M/Q acts faithfully on the n labeled pairs of roots of the conjugate radicands, respecting the regular G-action on the labels. This embeds its group in (C₂)^G ⋊ G; both sides have order 2^n n, so the embedding is an equality. The same marked valuation forces the stabilizer of A in G to be trivial, hence Q(A)=F and Q(w)=L. In particular M is the normal closure of L itself.

Finally p ramifies in L/F by the order-one condition. Taking each new p outside the ramification sets of all previous L proves infinitude over this one fixed base.

## An elementary Gaussian example

For F=Q(i), the conic point (i,0) gives the parameter

    r=i(1+3t²)/(3t²−1),    k=2it/(3t²−1).

Taking t=(1+2i)/2 makes w² equal to (−23809+32304i)/(−13+12i)^4. Its norm has odd valuation at 37 (the numerator norm is 1610416897, divisible by 37 but not 37², and the denominator norm is a power of 313). Hence this is a dihedral quartic over the *imaginary* quadratic subfield Q(i), even though Q(i) itself has only degenerate points. In contrast to the real-base construction, no embedding of this nonnormal quartic has its sole quadratic subfield real.

This is a controlled global field construction for the auxiliary aligned curve, not a claim about the unrestricted Erdős problem.
