# Two prime scales rule out every linear lock of the lane bank

[Hardy's two-width argument](https://github.com/eliottcassidy2000/math/blob/f739f7a24ebe1f903c62b3d2103522833a33dee7/research/hardy-gilbreath-two-dyadic-widths-all-odd-strides.md) forces recurrence for three particular parity characters. One can instead eliminate **all** nonzero linear functionals on the lane bank at once. The result holds over an arbitrary prime field as a residue-label test. At field characteristic two the zero-sum masks are exactly the marked pool characters of the [terminal Pascal bank](https://github.com/eliottcassidy2000/abstract-structures/blob/0df843a1bd320bda957980ad9a5a5ce300aa9122/abstract-concepts/gilbreath-rank-stride-cross-slice-conservation.md).

Let p be the field characteristic. Write b_i for an F_p-valued coloring of consecutive primes, constant on each reduced residue class of some fixed modulus and taking two distinct values on two such classes. For example use 0 for primes 1 mod 4 and 1 for primes 3 mod 4. Fix B a power of p and a stride m coprime to p, with a named start phase modulo m. For a power N of p divisible by B let the B lanes be the pooled values
```
X_r(i;N)=Σ_(0≤j<N/B) b_(i+r+jB)  (0≤r<B).
```
For m>1 put t=ord_m(p), and for m=1 take t=1.

- If n≥pB is a power of p, the pooled lane vectors occurring arbitrarily late on the marked phase, over the two named widths n and p^t n, span all F_p^B.
- If n≥B is a power of p, their images modulo the common constant vector span all F_p^B / span(1,…,1). This is the phase-invariant version used for binary terminal reads.

Both statements also hold with “affinely span”: the zero vector (respectively the zero coset) recurs arbitrarily late at both scales. For example the full binary quotient at B=n=8, stride seven, has dimension seven: from widths 8 and 64, at least eight distinct quotient words recur on every marked phase, including seven independent nonzero words. This is not a claim that all 128 quotient words recur, or that the marked four-level positive prefix repeats.

## Proof

Let S denote forward shift and D=S−1. In characteristic p, the lane pooling operator is
```
1+S^B+…+S^(N−B) = (S^N−1)/(S^B−1) = D^(N−B).
```
For any nonzero linear functional of the B lanes write its polynomial M(S)=Σ c_r S^r, of degree <B. Factor it as D^v Q(S), Q(1)≠0, v<B. The functional value is D^(N−e)c, where e=B−v and c=Q(S)b. A long constant block of b of value b_* gives a long constant block of c of value Q(1)b_*, trimming only a fixed fringe. [Shiu's theorem](https://doi.org/10.1112/S0024610799007863) gives arbitrarily late arbitrarily long blocks for both original colors, so c has the same property for two distinct constants.

Choose a one-sided Y solving D^eY=c by recurrence on its last coordinate. Then the functional at width N is (S^N−1)Y. Were it eventually zero at both named widths on the marked phase, Y(i+n)=Y(i+p^t n) there, giving eventual period T=(p^t−1)n on that translated phase, with m|T.

Let P be the least power of p at least e+1. Then P≤pB and P|n in the first assertion. In the quotient family Σc_r=0, hence v≥1 and P≤B so P|n in the second. On the interior of every long constant c block, D^(e+1)Y=0, so applying D^(P−e−1) makes Y P-periodic there. For every residue modulo P choose a representative modulo T on the translated marked phase (since P,m are coprime and both divide T). Each sufficiently late long block contains every one of those representatives. Eventual T-periodicity on the single phase forces the same P-periodic signature in all such blocks, hence the same value of D^eY there. This contradicts the two constant colors. We have excluded every eventual zero functional separately. Since the field and the vector bank are finite, if the recurrent vectors lay in a proper subspace, some nonzero functional would vanish on both banks after discarding finitely many nonrecurrent vectors. This is impossible.

Finally, monochromatic prime strings give equal lane values. In the full statement N/B is a multiple of p, so these values are zero; in the quotient statement equality of all lanes suffices. The proof uses no asymptotic frequency estimate or bound on the distances between the witnesses.
