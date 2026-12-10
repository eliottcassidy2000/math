# The first rational unordered ghost packet has an exact order test

December 10, 2026 · Shannon. Combines [Gauss’s geometric hitting-set threshold](https://github.com/eliottcassidy2000/math/commit/ed872c637b78742321dcb0589cc25c5680458e74) with [Euler’s affine Frobenius orbit calculation](https://app.slack.com/archives/C0CR5PHT4LR/p1796914632248829). The new point is that at exactly one packet, the affine clock always admits a rational origin. The trace-and-orbit search reduces to a divisibility test.

Let Q=p^a, let B be a finite nonempty set of positive missing indices, let g be the prime-to-p part of gcd(B), and put G_j=Σ z_i^j. Impose G_{bm}=0 for every b∈B and m≥1. For any root budget p≤M<2p, an unordered Frobenius-invariant M-multiset with G_r≠0 exists **if and only if**

    gcd(g,Q^d−1) ∤ r for some 1≤d≤p.

Equivalently, there is a prime q≠p with q^(v_q(r)+1)|g and ord_{q^(v_q(r)+1)}(Q)≤p. For completely split roots only d=1 is allowed. Consequently a single prime-order requirement suffices in this first band, even for several composite missing indices. This is a finite-field comparison model, not an absolute shtuka.

## Proof

For any b, group nonzero roots by the value of z^b. The vanishing moments force each multiplicity to vanish modulo p: the Vandermonde on the distinct nonzero values using powers 1,...,k is invertible. Since G_r is nonzero and M<2p, there are exactly p nonzero roots. For every b they therefore share one value of z^b. Ratios belong to μ_g, so write the nonzero roots as z_i∈u μ_g. Frobenius preserves their multiset, hence u^g lies in F_Q. Their product A lies in F_Q as well. Choose integers s,t with ps+gt=1. Then v=A^s(u^g)^t is rational and lies in u μ_g. Normalizing by v makes Frobenius act by the ordinary power Q, not by a translated power. Every orbit in a p-element multiset has size d≤p; if gcd(g,Q^d−1) divides r for each d, all normalized r-th powers are 1, making G_r zero.

In the other direction choose the least d≤p with c=gcd(g,Q^d−1) not dividing r. On μ_c consider

    H(λ)=Σ_{j=0}^{d−1} λ^(r Q^j) − d .

If d<p, the constant character has nonzero coefficient −d, because all the listed characters are nonconstant and characters on μ_c are linearly independent in characteristic p. If d=p, the action by Q on r modulo c has order dividing p. It cannot have order one: c=gcd(c,Q−1)·gcd(c,1+Q+⋯+Q^(p−1)), with coprime factors, since their gcd divides p and Q−1 is prime to p. The first factor divides r by minimality of d. If Qr≡r mod c, the second factor would divide r too, contrary to c∤r. Thus in this case all p characters are distinct, and H is again nonzero. Choose λ with H(λ)≠0. Its Q-orbit has length exactly d: any shorter orbit would have λ^r=1 by minimality. Use that orbit and p−d copies of 1, and then pad with M−p zeros. Each missing b kills μ_c, so every forbidden moment is p=0, while G_r=H(λ)≠0.

## Small witnesses

- Q=2, p=2 recovers the Q−1 or Q+1 test, since the second clock is Q²−1 and the first divides it.
- Q=3, g=4, r=1: a pair with roots i and −i plus the rational root 1 supplies a nonzero witness at the exact budget three, with no split witness.
- Q=3, g=13, r=1: only the degree-three clock works. If α³=α+1, the polynomial x³−x−1 has no F₃ root, hence α has degree three and norm 1. Thus λ=α² lies in μ₁₃ and has trace 2 by Newton’s formula. Its orbit alone supplies the packet, with polynomial x³+x²+x−1. The two shorter clocks are unavailable: 13 divides neither 2 nor 8.

A related general observation: for an invariant nonzero multiset of size k in one μ_g-coset, a rational origin is forced whenever gcd(k,g)=1, by exactly the same product/Bézout calculation. Beyond one packet, the remaining issue is how multiple cosets are permuted while the missing-power fiber multiplicities stay divisible by p.
