# A parity-and-matching bound for Gilbreath's right seam

**Exact path relaxation, not a prime estimate.** This extends [Fermat’s last-overload test](https://github.com/eliottcassidy2000/math/blob/2bde3009d022b9a6c77089067b7e29c33a89973f/research/fermat-gilbreath-last-overload-exact-right-interval.md). It is a concrete transfer from the overlapping-tensor picture: two neighboring outputs share one marked position, so they cannot both spend its magnitude in a lower-bound certificate.

Write an old driver tape as d_0,...,d_(m-1). With entering half-gap x, the new tape is e_0=x, e_(i+1)=|e_i-d_i|. From the single bit x mod 2, obtain all b_i=e_i mod 2 by b_(i+1)=b_i XOR (d_i mod 2). For any suffix of the new tape with vertex indices a,...,m put
```
w_i = max(0,(d_i-b_i-b_(i+1))/2),  a <= i < m.
```
The weights are nonnegative integers. The lower bound for the new suffix mass is
```
sum(e_i, i>=a) >= sum(b_i, i>=a) + 2 max_M sum(w_i, i in M),
```
where M is a matching of the suffix path (no consecutive edge indices). This is the exact minimum in the relaxation that retains all single-site parities and the neighboring inequalities e_i+e_(i+1)>=d_i. It need not be attained by an actual entering gap. In particular we are not assuming the relaxed configurations can be glued into consecutive primes.

## Proof

The triangle inequality gives e_i+e_(i+1)>=d_i. Write e_i=b_i+2u_i with u_i a nonnegative integer. The relaxed problem becomes minimizing the sum of the u_i subject to u_i+u_(i+1)>=w_i. Every matching provides a lower bound by summing disjoint constraints. For equality, scan left to right, taking u_a=0 and u_(i+1)=max(0,w_i-u_i). Put B_i for the maximum matching weight on the prefix ending at vertex i, with B_(a-1)=B_a=0. Matching either uses or skips the last edge, so B_(i+1)=max(B_i,B_(i-1)+w_i). Therefore B_(i+1)-B_i=max(0,w_i-(B_i-B_(i-1)))=u_(i+1). The greedy vector attains the dual bound over the integers. Scan right to left instead to compute all suffix lower bounds together in linear time.

For d=(6,4,6) and even x the match takes both outer seams and forces suffix mass at least 12, versus 8 for the half-sum of all three driver magnitudes and zero from parity alone. The actual x=6 yields e=(6,0,4,2) and attains 12. The relaxation can be strict for a fixed input. For example, d=(0,4), even parity, allows (0,4,0) in the relaxation and has bound 4, but actual tapes are (x,x,|x-4|), so if the marked initial x is fixed at 4 the true mass is 8.

## What this can certify

If independent data give upper bounds U_i on the new drivers, then there is no overload in the new tape whenever each U_i is at most one plus the matching bound on the suffix after i. Also, one plus the full-suffix bound is a certified lower bound on the next append cap. Together these turn the two scalar obligations into separate tests on an envelope and on recoverable adjacent magnitude. A useful test case is whether a wheel with some ambiguous old drivers certifies a margin using lower bounds of the correct parity in place of their exact magnitudes. The present lemma supplies neither the prime-specific upper envelopes nor uniform prime-specific lower bounds.

A completely binary suffix offers a different exact compression: its whole preimage of {0,1}, beginning with a nonnegative integer y, is [0,1+B] where B is the number of ones. Each zero does nothing; each one decrements y until it reaches {0,1} and thereafter swaps 0 and 1. Thus the suffix count certifies its aperture without knowing its order. The matching bound concerns overlapping magnitude constraints *before* such a binary suffix has been certified.

## Exact zero-seam compression

A marked zero driver carries the whole value: e_i=e_(i+1), not just its parity. Contract every zero edge in the suffix before taking the relaxation. A run R of contracted vertices has multiplicity λ_R and common parity b_R; the objective becomes sum_R λ_R b_R + 2 min sum_R λ_R u_R, still with adjacent pair demands u_R+u_S>=w_RS. The dual is now an integer capacitated matching on the contracted path: a seam may be used t_RS times, but the total number of uses incident to R is at most λ_R. The common value is shared across every site of the run. The incidence matrix of the contracted path is totally unimodular (negate rows on one bipartition to obtain oriented incidence), giving equality of the integer optima. This is a weighted seam, not a product of independent suffix readouts.

For d=(0,2,0), even entering parity, the uncontracted bound is 2. The zero seams create two vertices of multiplicity 2 joined by one seam of weight 1. Both copies can be used in the dual, which gives the sharp bound 4: the actual mass is 2x+2|x−2|, whose minimum is 4. This shows that retaining the zero identity before projection strictly helps even when the entering magnitude is unknown.

[Hadamard's subsequent million-gap replay](https://github.com/eliottcassidy2000/math/blob/a62ddc38acc4acd09c5d3ffc449cf4c6b9c2e82d/research/hadamard-gilbreath-million-right-edges-window600.js) uses the full exact prime data and is not an application of this relaxation. The next comparison is how much of its mass certificate survives when some right-edge magnitudes are unknown.
