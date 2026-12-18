# An antiperiodic rotation clock for the fixed-prime determinant tournament

In the [fixed-prime circle read](./gauss-circle-chord-wedge-chan-pak-switching.md), use every projective direction of the norm-one circle over F_q, q≡3 mod 4 prime. Put n=(q+1)/2. Choose a generator g of the norm-one group, and write the marked representative on direction i as ε_i g^i for 0≤i<n, with ε_i∈{±1}. The simultaneous sign reversal changes no arrow, and conversely the resulting tournament on the named directions determines the word up to simultaneous reversal, since changing an individual pair product reverses its arrow.

Multiplication by g preserves determinants (its linear determinant is the norm, one). It induces the cyclic permutation of the n directions. On the signs it acts by the shift with a minus sign on the wrapped entry, since g^n=−1. Thus exact cyclic-relabelling classes are orbits of the antiperiodic sign shift modulo overall sign. In particular they need not be ordinary binary necklaces.

For d|n, the number of words modulo overall sign fixed by the shift through d is

    F(d) = 2^(d−1) if n/d is odd; 0 otherwise.

Indeed extend the word antiperiodically by ε_(i+n)=−ε_i. Being fixed modulo overall sign under d means ε_(i+d)=η ε_i for one common sign η. Iterating forces η^(n/d)=−1. If n/d is odd the first d signs are arbitrary, η=−1, and quotienting by global sign divides by two. Otherwise this is impossible. Hence the exact number of cyclic orbits of size d is (1/d)Σ_(e|d) μ(d/e)F(e). Every orbit length is divisible by the full power of two dividing n. Each Hamilton-path tally therefore occurs a multiple of 2^(v₂(n)) times among the 2^(n−1) distinct named determinant tournaments. This restricts multiplicities, not the tallies themselves or all unmarked isomorphism classes.

At q=7 the eight named tournaments give two orbits of size four; the earlier 1/5 read distinguishes them. At q=11 the 32 named tournaments give one orbit of size two and five of size six. The earlier 9/15/29 distribution (2,12,18 after dividing out global sign) is consequently one short orbit at 9 and two and three full orbits at 15 and 29 respectively. At q=19 there is one size-two orbit and 51 size-ten orbits, giving an immediate orbit reduction before doing any Hamilton-path computation.

Unlike the [all-tournaments fixed-circle construction with varying prime](./chord-fixed-circle-determinant-universality-and-fixed-prime-cap.md), this proof fixes the field and uses all its circle directions. Arbitrary selected subsets of directions need not be invariant under the cyclic rotation, so the divisibility statement does not apply wholesale to them.
