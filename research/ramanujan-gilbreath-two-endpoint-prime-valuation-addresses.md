# Two valuations give endpoint addresses on recurring consecutive-prime blocks

The [positive divisible run construction](https://github.com/eliottcassidy2000/math/blob/68ad249eb7658dc1b6c5c7bf60b29d36f2c0b4a0/research/gilbreath-positive-divisible-runs-at-all-finite-depths.md) marks the left edge of a supporting window by its increasing valuation. Two independently prescribed primes can mark **both** ends of that window, with opposite valuation slopes. This can be done on infinitely recurring blocks of actual consecutive primes. At the middle depth this gives a sharp odd-cycle probe law. It does not affect the leading wall of Gilbreath's conjecture.

## Two-endpoint construction

Fix the number m of primes required, two distinct marked primes p,q (either may equal 2), a divisibility modulus Q for half-gaps, and digit precision e≥1. Take k large enough for [Banks–Freiberg–Turnage-Butterbaugh, Theorem 1](https://arxiv.org/html/1311.7003v3), with common slope 1. Choose increasing integers A_1<...<A_k and decreasing B_1>...>B_k, with gaps ≥e and all valuations large enough for admissibility and Q. Choose independently any p-adic and q-adic unit residues u_j,v_j modulo p^e,q^e.

Write the offsets as 2b_j. Impose
```
b_j ≡ p^A_j u_j (mod p^(A_j+e)),
b_j ≡ q^B_j v_j (mod q^(B_j+e)).
```
At other primes impose divisibility by Q and by each prime ≤k. At p,q the chosen valuations already ensure those requirements. CRT now permits choosing each positive b_j recursively with b_(j+1)>S b_j, taking S=2^(m+1), for example. The offsets are admissible: every prime ≤k misses a residue since the offsets coincide at zero, and larger primes cannot be exhausted by k offsets.

The theorem supplies a fixed selected tuple j_0<...<j_(m−1) and infinitely many translated occurrences as consecutive primes. For an order-r forward difference on indices j_i,...,j_(i+r), the last term dominates the others: their total magnitude is at most (2^r−1)/S times the last term. Thus every subsequent absolute half-gap fold agrees with the signed difference X_(r,i)=Δ^r b_(j_i), for 1≤r<m. The marked valuations and unit residues obey
```
v_p(X_(r,i)) = A_(j_i),      X_(r,i)/p^A_(j_i) ≡ (−1)^r u_(j_i) mod p^e,
v_q(X_(r,i)) = B_(j_(i+r)),  X_(r,i)/q^B_(j_(i+r)) ≡ v_(j_(i+r)) mod q^e.
```
Indeed all the other terms of the binomial difference have valuations ≥e above the unique extremal endpoint for the relevant prime. Both endpoint labels are recovered from a single cell's two valuations if the source CRT bank is known. The p-marker moves down the lower endpoint list, while the q-marker moves down the upper endpoint list. The construction prescribes the entire *source* list of valuations and units before extraction, not which subsequence of labels the prime theorem selects.

## Exact middle-layer read budget

Take m=2r+1, r≥2. Request only cells from the two adjacent half-gap depths r−1 and r. Reading one cell reveals its two endpoint labels; this is a named observation, not an arbitrary linear code. The allowed unordered edges on the m positions have lengths r and r+1. These are exactly the cyclic edges x↔x+r modulo 2r+1, and gcd(r,2r+1)=1, so the marked graph is a single odd cycle.

To expose every position at least once takes exactly r+1 reads (an edge cover of the odd cycle). To still expose every position after any one known physical read is erased, **all 2r+1 reads are necessary and sufficient**: each vertex has only two incident reads. This is the degree-two Moore-type odd-cycle mechanism, now with an actual two-prime address on each read. The lower bounds are statements about literal exposure, not information-theoretic lower bounds on inferring omitted labels from the order of a particular selected tuple. Like the [joint clean and erased runner margins](https://github.com/eliottcassidy2000/math/blob/a73f1318782b7a3981d4258a31bd4bb572f604c2/research/lonely-runner-fifth-grid-joint-clean-and-erased-margin-fifty-six.md), changing the guarantee changes the optimum named bank. Unlike the [observed depth-127 thirteen plateau](https://github.com/eliottcassidy2000/math/blob/2758ec8d8e9e03670d844b5ec20521a2bb364256/research/littlewood-gilbreath-odd-divisibility-runs-actual-primes-1e9.md), this family has positive height and no repeats throughout the finite triangle.

At a single depth r−1, the two endpoint projections expose all positions iff m≥2r; otherwise the middle 2r−m positions are invisible to this literal endpoint read. None of the constructed blocks is anchored at prime 2, and neither their search height nor the first-hit boundary is controlled.
