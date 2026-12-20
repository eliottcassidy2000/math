# The all-width ordinary jet precision law needs only two low-register minima

This extends the [prime-power boundary cutoff](https://github.com/eliottcassidy2000/math/blob/5e923271742cf1da0af051c6e697c6c7c71594a7/research/bsd-ordinary-power-boundary-jet-cutoff.md). Set N=t-1 for t ordinary jets and assume N>=1 (t=1 has cutoff D). Let q be prime, B=q^h the smallest q-power greater than N, and K=D+N-s for an attempted saving s in 1,...,N off the termwise length D+N. Write K=BH+r, 0<=r<B.

For 0<=j<=N, subtract j from r in exactly h base-q digits. Let b_r(j) count all low-digit borrows, *including* any borrow out of the h-th digit. Keep two minima:
```
U(r) = min {N-j+b_r(j) : 0<=j<=N, j<=r}
V(r) = min {N-j+b_r(j) : r<j<=N}.
```
An empty minimum is infinity. Then the exact cutoff test is
```
(q+g)^K=0 mod (q^D,g^(N+1))
   iff U(r)>=s and v_q(H)>=s-V(r).
```
A nonpositive requirement is automatic and v_q(0)=infinity.

**Proof.** The j-th coefficient requires v_q(binomial(K,j))>=s-(N-j). Kummer's borrow count follows directly by writing the factorial valuations as sums of floors (or base-q digit sums). If j<=r, the subtraction borrows only inside the low register. If j>r, the outgoing borrow propagates through precisely the initial zero digits of H, adding v_q(H) beyond the already counted exiting borrow. If H=0 and j>r, this is the zero binomial coefficient. Taking the two minima yields the test, including K<N. This is an intrinsic multiplication cutoff by evaluation on 1, and says nothing about which mixed-family elements occur in the manuscript.

**Uniform precision law.** For D uniform over a full period (e.g. B q^N), write S for the maximum saving. Translating D by N-s preserves uniformity, then r and the higher block H are independent uniform residue registers. Consequently
```
P(S>=s) = (1/B) sum_{0<=r<B, U(r)>=s} q^(-max(0,s-V(r))).
```
This evaluates exact densities using fewer than q(N+1) low cells, regardless of the exponential full period. Both minima can be tabulated by subtracting bivariate digits: track the two incoming borrows for r-j and N-j, try each possible digit j_i, add the digit of N-j times q^i plus the outgoing r-j borrow to the cost, and finish with no borrow out of N-j. The two possible outgoing r-j bits select U,V. There are four states and q choices per state, O(q h) per low cell. The vertical register is a single geometric valuation, not an independent copy for each j.

Two endpoints have simpler formulas. First saving requires exactly one or more borrows in K−N (j=N is the only coefficient needing gain). If N has digits N_i, its frequency is 1-prod_i(1-N_i/q). At *full* saving s=N, necessarily K=D>=N (else the top surviving coefficient g^K is a unit), and the exact condition is
```
q^M divides D,  M=max_{1<=j<=N}(j+v_q(j)).
```
Indeed j=1 forces v_q(K)>=1. Induct on i using j=q^i<=N: once v_q(K)>=i, the formula v_q(binomial(K,q^i))=v_q(K)-i follows from the product K/j * product_{1<=z<j}(K-z)/z, since z<q^i; thus v_q(K)>=i+q^i. Eventually q^h divides K, and the same product gives v_q(binomial(K,j))=v_q(K)-v_q(j) for every j<=N. This yields necessity and sufficiency. Full-saving frequency is therefore exactly q^-M. For q=2 and t=11 the first two tails are 3/4 and 7/16, and the last is 1/2048.

**Ramified application and archives.** Under [Hadamard's fixed-geometric-length splitting](https://github.com/eliottcassidy2000/math/blob/e7826d1e56e473b57ad50f9d71a25368244482a8/research/hadamard-bsd-wild-ramified-shortening-packets.md), only the longest packet (length ceil(T/e)) controls intrinsic vanishing, since every shorter marker truncation is its quotient. At fixed bracket exponent use that exponent for t instead. This connects the [Ferrers residue-tree precision](https://github.com/eliottcassidy2000/math/commit/e89af5ec9fe113a652735599f5f2b884fe56a005) distinction between known digit debt and joint extra precision, the [Collatz tilted endpoint register](https://github.com/eliottcassidy2000/math/blob/03e37b81aba9a4fe70af5ce2fb12328fa9e95e42/research/collatz-first-hit-endpoint-budget-local-law.md) distinction between a low cutoff and a high-address extension, and the [four-label carry law](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/kaczynski-observation-gluing-atlas.md) theme of reading only the future runs that cross a seam. The two registers here are exact for the local vanishing question, not a proof of rank extraction.

Checked 2,484,709 comparisons with direct binomial valuations by recurrence, primes 2,3,5,7,11, 1<=N<=70, D=1,...,140 plus up to 60 extra precisions per N near higher powers of q. Both forced-zero coefficients (j>K) and the carry-free shelf were included.
