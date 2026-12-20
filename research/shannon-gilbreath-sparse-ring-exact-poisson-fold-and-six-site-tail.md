# Exact Poisson folding law in every sparse-ring phase

[Weil's four-site tail](https://github.com/eliottcassidy2000/math/blob/3adb58afcbea3e0af9a0a4c81dba3bd3c2222482/research/weil-gilbreath-sparse-ring-four-site-secondary-dyadic-tail.md) extends to an exact all-count identity and a six-site term. Use [Hardy's sparse Poisson limit](https://github.com/eliottcassidy2000/math/blob/37600c390a4e1f983a1eb90549f686c4aa68f3fa/research/hardy-gilbreath-sparse-ternary-ring-poisson-deficit-tail.md): V_eta is the order of the characteristic-two sum of (1+z)^U over Poisson(eta) many independent marked 2-adic sites. Let h<j≤2h with h dyadic, s=j−h, and l the least power of two ≥s.

## Exact conditioning reduces the whole tail to one biased parity code

Let C_s be the binary span of the s Lucas read rows (1[r & k = k]) for k=0,…,s−1, on ranks 0≤r<l. Then
```
P(V_eta ≥ j) = exp(−eta) cosh(eta/h)^h
               · 2^(−s) Σ_(c∈C_s) sech(eta/h)^((h/l) wt(c)).
```
Subtract exp(−eta) for the finite part of the tail. The code rank is exactly s by the triangular Pascal matrix. This formula involves at most l ranks, and at a dyadic endpoint s=h it collapses to the single-depth cosh law with 2h bins.

Proof: split each residue bin modulo h into its two children modulo 2h. Their independent count variables are Poisson(eta/(2h)). Passing to degree h means the sum of the two children is even, independently in every bin. This costs exp(−eta) cosh(eta/h)^h. Conditional on this, the parity marker in that bin is one exactly when both children are odd. Its sign expectation is sech(eta/h), by dividing cosh(eta/(2h))²−sinh(eta/(2h))² by their sum. These markers are independent. Modulo z^(2h), the surviving polynomial equals z^h times the sum of marked bin monomials (1+z)^r: this is the Frobenius identity (1+z)^h=1+z^h. Reduce modulo z^s and fold r modulo l. The l independent folded marker signs have expectation sech(eta/h)^(h/l). Character orthogonality for the s Lucas reads gives the exact formula.

## Third-order tail

For six marked sites the potentially leading occupancy has three distinct bins with two sites each. There are 15 pairings and the probability of this pattern is 15(h)_3/h^6, with (h)_3=h(h−1)(h−2). Each pair independently splits with probability 1/2 at the next bit. No split passes; one or three splits fail the constant term. Exactly two splits pass precisely when those two occupied bins match modulo l, with probability (h/l−1)/(h−1). Occupancies 4+2 and 6 contribute at most O(h^−4). Consequently the conditional six-site tail is (15/(8h³))(1+3/l)+O(h^−4), uniformly in the subphase. Eight or more sites contribute O_eta(h^−4) by the single-depth cosh formula and its nonnegative count expansion. Combining the two- and four-site terms yields
```
P(V_eta ≥ j, V_eta finite)
= exp(−eta) [
    eta²/(4h)
  + (eta⁴/24)·(3(1+1/l)/(4h²) − 1/h³)
  + (eta⁶/720)·15(1+3/l)/(8h³)
] + O_eta(h^−4).
```
For the ternary mixture, combine the two intensities as in Hardy's theorem. This is a synthetic sparse-ring law; no periodicity or Poisson assumption on primes is made.

Archive parallels: [first-hit cones](https://github.com/eliottcassidy2000/math/commit/0feb088178100a566766539ab948341f1fdef536) motivate retaining the next marked layer; [rooted observation](https://github.com/eliottcassidy2000/math/commit/4a4913a5531c24b8aa9029a97034142a98e39cfb) motivates distinguishing which pairs split; [the guarded ternary address](https://github.com/eliottcassidy2000/math/commit/a2091d94da3c06b1a62f2b3ef3fc401d05f146c6) illustrates the difference between a local digit phase and the next retained address.
