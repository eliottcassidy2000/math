# Least self-activated Mersenne clock and its exact stabilization schedule

Ordered session 186/223 · directory 000145 (000145-arbitrary-gates-superlinear-bound; manifest-only). Independent arithmetic continuation of 144.

Define C(D)=lcm(D, ord_p(2) for all odd p|D). A clock is self-activated iff C(D)=D: every odd prime in its own support can give a direct valuation read of a Mersenne rung Du. Iterate from D_0. The iterates stabilize at the unique least self-activated multiple of D_0.

Proof: draw the directed order-dependency graph p→q for q|ord_p(2), marking the edge by v_q(ord_p(2)). Include 2 as a sink. Each edge strictly descends in prime size; an odd child q satisfies p≥2q+1, since q is an odd divisor of p−1. The eventual support is the finite descendant closure of the original support. The final exponent of q is the maximum of its initial exponent and all incoming edge labels from the closure; no multiplicative accumulation is needed. The update is monotone for divisibility, proving minimality. A shortest directed distance δ(p) from the original support determines exactly when p becomes available (at round δ(p)); a positive exponent demand on edge p→q first becomes available at round δ(p)+1. Therefore the exact last changing round is
max over q with final exponent exceeding initial of the minimum δ(p)+1 among incoming edges carrying that final exponent.
An empty max is 0. This distinction between a longest dependency chain and the earliest certified max-height arrival is essential.

The number of rounds is at most floor(log₂(P+1))−1 for original maximum prime P≥3, from the halving of odd-prime sizes at each step and possible final edge to 2. This is an actual descending graph, unlike an assumed Collatz termination certificate.

Exact finite sieve through 200,000 (factor p−1, repeatedly divide its candidate order by each prime q if modular 2^(d/q)=1, then apply the max-label recursion). First record primes for rounds 0,...,9:
2,3,7,23,47,283,719,1439,2879,86371.
The longest dependency-path depth instead first reaches 9 at 34549 and 10 at 138197; shortcut arrivals prevent that path depth from becoming the actual round count. Example 719 has final clock 2²·5·11·89·179·359·719. The 1439 rung is exactly 1440−1, and extends that record. The 89 branch of the 719 chain terminates through 11,5,2. This is a genuine arithmetic intersection of the older ±100/89−11 residue motif, 1440 numerology, and the Collatz ternary-tree distinction between first arrival and eventual join. It gives a provable fixed-point example for the tower programme, but not an equivalence to ordinary automorphism towers or Collatz.

Census method is fully specified above; the descending order computation and closure are elementary. No unverified primality outside the tested range is asserted.