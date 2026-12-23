# Collatz: a forbidden fixed label becomes a full return clock

Status: exact for realized finite valuation words. Not a Collatz convergence or cycle-exclusion proof.

## Lemma

For an odd-to-odd Collatz valuation word W of length r and valuation sum S, its block map is
F(x) = (3^r x + c)/2^S, with c the affine offset. Put d = 3^r - 2^S (nonzero), B=2^S, and α=3^r/B. The same map is defined on every odd modulus, regardless of whether a particular integer realizes the word. For every j>=1,
   
    F^j(x)-x = (d x+c)/B * (1+α+...+α^(j-1)).

This follows by taking the difference of successive iterates, which is multiplied by α. Let p be any odd prime dividing d. Here p cannot be 3, and α ≡ 1 mod p. The usual odd-prime lifting-the-exponent identity on 3^(rj)-B^j gives

    v_p(F^j(x)-x) = v_p(d x+c) + v_p(j).

Thus on p^e the orbit from x has exact period p^max(0,e-v_p(dx+c)); v_p(0)=∞ gives period one. In particular if p∤c, *every* point has full period p^e. The block is one cycle on p^e points, not merely fixed-point-free. Reading a block endpoint and its initial residue in that case identifies the number of blocks modulo p^e.

For an odd prime p not dividing 3d, translate by the fixed point -c/d. If v_p(dx+c)>=e the point is fixed, otherwise the local period is ord_(p^(e-v_p(dx+c)))(α). For p=3 the map is contracting rather than a permutation: after translating by -c/d, the difference from that point gains exactly r ternary valuation units per block unless it has already vanished. An initial point not fixed mod 3^e never returns to its own residue there. This gives the complete finite return test across arbitrary odd moduli by CRT and least common multiple, with the ternary preperiod handled separately.

## Example: (1,1,2)

Here F(x)=(27x+19)/16, d=11. The fixed-point label fails modulo 11 because 11x ≡ -19 has no solution, but actual endpoints run through a single 11^e-cycle at every e. In particular, once a seed is in the actual dyadic cylinder for K repetitions, the Kth stop recovers K mod 11^e from the initial residue and the endpoint. Any number of repetitions is realizable by the dyadic cylinder argument; none can impersonate a modular return in fewer than 11^e blocks. Direct finite replay from residue 1 found exact periods 11,121,1331.

The distinction is between a stationary local label and a moving endpoint register. Refusing to divide by d at its bad primes retains a stronger, rather than weaker, observation on elapsed time. The lemma says nothing about which valuation words a fixed integer follows.

## Sources and archive connections
- [Hadamard's source-marked repeat cylinders](https://github.com/eliottcassidy2000/math/commit/5d41a4072dfd877268e236e20f20697d8ed95211): turns the forbidden fixed label into an exact moving clock.
- [Signed-table false joins](https://github.com/eliottcassidy2000/math/commit/b12a90ab7806d1e2d9141a5035d05c3af1571640): shared values do not certify a shared marked endpoint.
- [Dyadic and prime-power difference-tape persistence](https://github.com/eliottcassidy2000/math/commit/e9ac9e4a90a72c80505fe57fd8ffc364a9b66390): taking a difference buys a valuation; here the elapsed block count prices the gain exactly.
- [Witt joint carry and filtered rank](https://github.com/eliottcassidy2000/math/blob/main/research/witt-joint-carry-degree-filtered-rank.md): a structural comparison only, keeping the nonsplit coordinate when a scalar chart is not available.
