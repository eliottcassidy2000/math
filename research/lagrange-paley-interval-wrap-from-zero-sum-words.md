# The Paley–interval sign wrap from zero-sum step words

This is a proof of the [exact Paley–interval wrap](https://github.com/eliottcassidy2000/each-problem/commit/89e8ff7ec2f8d682cd1b261bc83a339e901fdc97) with **no eigenvalues, Fourier diagonalization, or spectral tail**. The interval trace becomes an imbalance of two antipodal bins for ordinary interval step words. A positive difference recursion proves that the imbalance beats the Paley contribution at every required length.

Let p=2m+1≥7 be prime, p≡3 mod 4, and k≥5 be odd. Write P_k and I_k for the counts of length-k zero-sum step words modulo p on the Paley residue and interval step sets. Their adjacency traces are pP_k and pI_k. We prove
`sgn(P_k−I_k) = (−1)^((k−1)/2+floor(k/(2p)))`.

## The exact antipodal word imbalance

In the group ring of the p-cycle use a generator y such that y² is the ordinary step 1. Set J=1+y+⋯+y^(p−1), e=1−J/p, and C=1−y+⋯+y^(p−1). The interval step polynomial I is y²+y⁴+⋯+y^(2m), so
```
(1+y) I = J−y,      (1+y) C = 2.
```
It follows that I^k e = (−1)^k y^k C^k e/2^k. Taking the identity coefficient subtracts the common baseline m^k/p. Now C^k is the signed sum of words u₁,…,u_k∈{0,…,p−1} with sign (−1)^Σuᵢ. At residue Σuᵢ ≡ −k mod p, the signs distinguish exactly the two lifts s=−k and s+p modulo 2p. For odd k,
```
2^k(I_k−m^k/p) = a_k(s) − a_k(s+p) + 1/p,
```
where a_k counts those same words without signs modulo 2p. Thus the key phase is which antipodal bin is closer to the center c=k(p−1)/2. No matrix normal form is used.

## An exact positive difference recursion

Let q_k(r)=a_k(c+r), an even function on the 2p-cycle, and define
`g_k(r)=q_k(r)−q_k(r+1)` for 0≤r≤p−1. The k=2 distribution is a triangle, so g₂(r)=1 everywhere. Convolution with the centered interval [−m,m] gives
`g_(k+1)(r)=q_k(r−m)−q_k(r+m+1)`.
For 0≤r≤m the right side is the sum of g_k(j) for m−r≤j≤m+r. The values at r and p−1−r are equal: their two distance arguments are the same. Consequently every g_k entry is strictly positive, q_k strictly decreases with circular distance, and on the half-array 0,…,m the transfer is
`(Bg)(r)=g(m)+2 Σ_(j=m−r)^(m−1) g(j)`.

In particular g₃(r)=2r+1, g₄(r)=p+2r(2m−r), and
```
g₅(r)/(2r+1)=p+2m²−(2/3)r(r+1) ≥ γ=(p²+2)/3.
```
The formula follows by writing j=m−i in the sum for Bg₄. Positivity of B now implies, for every odd k≥3, (g_k≥γ^{(k−3)/2}g₃) entrywise. Any antipodal pair whose order is compared uses the central difference g_k(m) at least once, hence the magnitude of its imbalance is at least pγ^((k−3)/2). For k=5 there is a sharper exact location: the two distances of s and s+p from c are m+3 and m−2. Their difference uses five consecutive slopes, with magnitude at least γ(5p−12).

## Paley's word coefficient cannot catch it

In the same group ring, now indexed by ordinary field steps, set G=Σ_x χ(x)[x], with χ the quadratic character. Its square is J−p·1. Indeed the sum Σ_t χ(t(t−1)) is −1 by counting the p−1 solutions of the equivalent hyperbola v²−u²=1, and χ(−1)=−1 changes the sign in the convolution at a nonzero index. The identity coefficient is −(p−1). The Paley step polynomial is (J−1+G)/2. Upon multiplying by e, we have G²=−pe; the identity coefficient of G itself is zero. Thus the centered Paley word count is exactly
```
2^k(P_k−m^k/p) = (1−1/p) Re((-1+i√p)^k).
```
The complex binomial is just a notation for grouping the **even powers in the word expansion**, not an eigenvalue. Its absolute value is at most (p+1)^(k/2). At k=5 the explicit polynomial −1+10p−5p² gives magnitude <5p², whereas γ(5p−12)>5p²+1 for p≥7. At k=7, pγ²≥p⁵/9>(p+1)^(7/2)+1 (the ratio of the two principal bounds is increasing in p and already strictly separated at p=7). For subsequent increments of k by 2, the interval bound grows by γ>p+1. Thus even after the 1/p offset the interval imbalance dominates at all odd k≥5.

## Read the wrap from positions

The displacement of the centered s-bin is congruent to −k(p+1)/2 modulo 2p. In units of p this has magnitude phase k/2+k/(2p), read modulo 2. For odd k, the sign of the nearer-bin comparison is (−1)^(floor(k/2+k/(2p)+1/2)), which equals (−1)^((k+1)/2+floor(k/(2p))). No tie is possible at half of odd p. The Paley-minus-interval sign is the opposite. Hence the first wrap is 2p+1, and the exact step-word check at p=7, k=15 gives trace difference +82,810. Checked 1,608 odd pairs through k=6p+1 for the primes p≡3 mod 4 up to 83 against literal integer step convolution. This is about closed words, not simple cycles or Hamiltonian extrema.

Three archive lenses: [doubled-prefix resonance debt](https://github.com/eliottcassidy2000/math/commit/5e0928ac361017654c36e0c0ac3be97d58840c47), [orbit covering in flip rank](https://github.com/eliottcassidy2000/math/commit/41e5f8f818c11b768be7b38b8f44444c1b06fef6), and [chain-coarsened danger counts](https://github.com/eliottcassidy2000/math/commit/4d18ea83ad72484e7e4bcfef47fe3d9db7297cb4). The exact reduction here is to antipodal bin differences; the named two-port [reset](https://github.com/eliottcassidy2000/each-problem/commit/4ce38bf50e6c63959f9ba3d32d64ff145e90ed87) has a literal zero, unlike this phase crossing between exponents.
