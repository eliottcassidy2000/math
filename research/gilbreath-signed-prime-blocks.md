# Signed second rows at the scale of a possible four

**PROVED with the cited short-interval theorems.** Fix
\(\alpha=21/40\). There exist absolute constants \(C,A>0\)
with the following property for all sufficiently large \(M\).
Put
\[
                     T=\left\lceil C M^\alpha/\log M\right\rceil .
\]
Take \(m\ge T\) consecutive primes \(3<p_1<\cdots<p_m\le M\).
Let \(q_1,\ldots,q_m\) be increasing or decreasing positive
integers at most \(M\), with no prime divisor at most \(Z\),
where \(Z\ge2\) is arbitrary. Use positive half-distances
\(g_i=(p_{i+1}-p_i)/2,\ f_i=|q_{i+1}-q_i|/2\). Let \(D_Z\)
count omitted \(Z\)-rough integers strictly between the two
extreme \(q\)'s. If
\[
        f_{i+1}-f_i=\lambda(g_{i+1}-g_i)\quad(1\le i\le m-2),
                \qquad \lambda>0,                               \tag{1}
\]
then
\[
 \boxed{\quad (q_i)=(p_i),\ \lambda=1
               \quad\text{or}\quad D_Z\ge m/(\log M)^A .\quad}   \tag{2}
\]
In particular this recovers a long prime block uniquely among
consecutive rough blocks at **any** cutoff under the same ceiling.
All the \(6k\pm1\) bins may change. If \(Z\) exceeds a sufficiently large
absolute constant, in (2) it suffices to count omitted **primes**.
We also allow a target made entirely of primes greater than
three with **no** roughness assumption, counting omitted primes
in place of \(D_Z\).

This improves the length threshold in the
[earlier signed-row theorem](gilbreath-rough-affine-obstruction.md#rigidity-from-just-the-signed-second-row)
from \(M^{7/12+\epsilon}\), with extra freedom in the competitor.
The [same-bin argument](gilbreath-prime-strip-pins.md) instead
allows unrestricted changes in the signed row. Both results
retain the order of the prime vertices.

## A local count and the actual entrance depths

Partition the vertices into \(\lfloor m/T\rfloor\) consecutive
blocks with sizes between \(T\) and \(2T-1\). On each block
choose any positive scale, even after examining both words.
Use the same definition of omissions as in (2).
Let \(E\) count the internal failures of (1), summed over
these blocks. Let \(V\) be the number of vertices with \(q_i\ne p_i\).
Then
\[
                      V\le 2TE+(\log M)^A D_Z .                 \tag{3}
\]
Indeed each block with any failure costs fewer than \(2T\)
vertices. Every remaining nonidentical block pays for its whole
length by (2), and the open target intervals are disjoint.

If **every** block must be nonidentical, we may replace \(V\)
by \(m\) in (3). This holds in each of the following situations.

* Two distinct ordered consecutive prime blocks with labels
  greater than three. Two shared adjacent labels in order would
  identify both traversals. Thus \(E\ge\lfloor m/T\rfloor\) for such a pair.
* Two strips of different depths \(2\le u,v<T\), even on
  different bins. By definition a strip of depth \(u\) has \(D^{u-1}g\equiv1\)
  modulo three throughout, with \(D\) absolute difference.
  Agreement of \(\max(u,v)+1\) vertices makes the later row
  zero modulo three in one list and one in the other.
* Two distinct increasing reconstructions of the same depth
  \(u<T\) on the same ordered bins. Agreement on \(u\) signs
  propagates in either direction by the
  [one-sign decoder](gilbreath-six-collatz.md#one-new-sign-or-rejection).

For the direct \(6\to4\to3\to2\) branch, the
[three-decrease bound](gilbreath-three-decreases.md)
puts every possible late entrance below \(T\), enlarging \(C\)
once. Its terminal length is \(m=M^{1-o(1)}\) at the true
endpoint \(M\). Thus for a competitor as above with
\(D_Z=o(m/(\log M)^A)\) one needs at least
\(M^{19/40-o(1)}\) signed discrepancies. The conclusion also
applies to predictions of the signed differences followed by
arbitrary re-selection of the positive scale in each block.
It does not follow from agreement of parities or of comparison
signs alone.

## Proof of (2)

Use the following inputs.

1. In any interval of length \(H\ge C_0 M^\alpha\) below \(M\),
   the number of primes is \(\gg H/\log M\) by the
   [Baker–Harman–Pintz bound as stated in Alweiss–Luo, (1.3)](https://arxiv.org/pdf/1707.05437#page=2).
   The upper bound is \(O(H/\log H)\) by the
   [elementary upper sieve](gilbreath-prime-strip-pins.md#the-elementary-sieve-used-above)
   with just the class zero forbidden.
2. For any **fixed** integer \(W\), a fixed number of consecutive
   primes all equal to 1 modulo \(W\) can be forced in such an
   interval after increasing \(C_0\). In particular there is
   an absolute \(C_1\) bounding at least one half-gap there.
   The gcd of pairwise differences of all half-gaps is one
   by the [fixed-depth construction at row zero](gilbreath-three-decreases.md#fixed-depth-lemma-at-exponent-2140).
   Each application can use a subinterval starting at a value
   comparable to the right endpoint.
3. A quantitative form needed for the **target** is that there
   are \(\gg H/(\log M)^b\) disjoint pairs of primes at distance
   at most a fixed \(2C_2\), with fixed \(b\). Use
   [Alweiss–Luo, Corollary 1.2](https://arxiv.org/pdf/1707.05437#page=4)
   with \(x\) the right endpoint of the interval and \(h\)
   half its length. Discard endpoint pairs, and choose disjoint
   pairs greedily. Only a bounded number of pairs is lost per
   chosen pair. We use no assertion of positive density of
   bounded prime gaps.

The constants in item 2 will involve only one fixed auxiliary
prime after the other bounds have been chosen. The upper
sieve forces the source span \(H=p_m-p_1\) to be at least
\(c_0m\log M\) for some absolute \(c_0>0\), since \(H\ge m-1\)
and \(\log m\gg\log M\). Choose \(C\) sufficiently large
throughout.

First suppose \(q_i>1\) for all \(i\). We can also allow the
separate case of a list entirely of primes greater than three,
counting its omitted primes instead of \(D_Z\). We will test small prime divisibility
only on ranks in the middle half of the list.

By (1), \(f_i=\lambda g_i+d\) for a constant \(d\). All
half-gaps are integers. Item 2 implies \(\lambda\) is a positive
integer by Bézout. Also \(d\in\mathbb Z\) and \(d\ge-\lambda C_1\)
since the source has a small gap. In particular the span of
the target is
\[
     H'=\lambda H+2(m-1)d\ge\lambda H/2 .
\]
Suppose first that the number of omitted primes is at most
\(m/(\log M)^b\) times a sufficiently small absolute constant.
This is necessary under the analogous assumption on \(D_Z\)
because the whole target interval lies above \(Z\).
The lower prime count in item 1 now gives
\(H'\ll m\log M\), hence \(\lambda\le C_3\) for an absolute
constant. By item 3, at least one pair of primes at distance
at most \(2C_2\) is fully included in the target. Some target
half-gap between them is at most \(C_2\), even if rough
composites intervene. It follows that
\[
                          -C_1 C_3\le d\le C_2 .
\]

Choose a fixed odd prime \(\ell>\max(C_1 C_3,C_2,3)\).
We may now assume \(Z\ge\ell\) for rough targets when bounding
omitted rough integers. Indeed at any lower cutoff all numbers
congruent to 1 modulo \(\prod_{p\le\ell}p\) are rough, giving
\(\gg_\ell H'\gg_\ell m\log M\) of them and more than enough
omissions. Apply item 2 to obtain \(\ell\) consecutive source
primes congruent to 1 modulo \(\ell\) within the middle half
by ranks. Its span is again \(\gg m\log M\) by the upper sieve.
The target labels at these ranks exceed \(\ell\), even when
traversed in reverse. Their successive steps are all
\(\pm 2d\bmod\ell\), with fixed sign. None of the labels
is divisible by \(\ell\). Thus \(\ell\mid d\) and \(d=0\).

Finally \(q_i=\sigma\lambda p_i+c\) with \(\sigma=\pm1\),
\(|c|\ll M\). If \(c=0\), positivity forces \(\sigma=1\)
and \(\lambda>1\) would miss every target prime. If \(c\ne0\)
we show that only \(o(H/\log M)\) of these values can be
prime, contradicting the required \(\gg H'/\log M\).
Indeed use the [same upper sieve](gilbreath-prime-strip-pins.md#the-elementary-sieve-used-above)
with length \(H\), \(B=\lfloor H^{1/12}\rfloor\), and forms
\(t,\sigma\lambda t+c\). For primes \(5\le r\le B\) not
dividing \(\lambda c\) there are two distinct forbidden classes.
Drop all other sieving primes, allowing \(O(B)\) exceptions for
small prime values of either form. With \(D_0=6|\lambda c|\),
the squarefree harmonic sums up to \(\sqrt B\) with
\((a,D_0)=1\) are each
\[
       \gg \log B\,\prod_{r\mid D_0}(1-1/r)
                        \gg \log B/\log\log M .
\]
The first inequality follows by removing the factors of \(D_0\)
and square factors from the ordinary harmonic sum. For the second,
the [Euler product bound in (7)](gilbreath-prime-strip-pins.md#long-blocks-with-arbitrary-omissions)
costs \(O(\log\log M)\) through \(\log M\). Above this threshold
the logarithm of the inverse product is \(O(1)\) by counting
prime factors. Restricting the two variables to be coprime
costs at most a fraction \(\sum_{r\ge5}r^{-2}<1\) as in the
cited proof. Thus the sieve denominator is
\(\gg(\log H/\log\log M)^2\). Its upper bound for simultaneous
prime values is
\[
           O\left(H(\log\log M)^2/\log^2 M+H^{1/3}+B\right),
\]
as required. Enlarge \(A\) beyond \(b\) to absorb the constants.

If the target contains 1, it is an endpoint. Remove that endpoint
and its mate in the source and apply the proof to the remaining
lists, allowing a factor two in the length threshold. Agreement
on them gives \(\lambda=1\) and \(d=0\), so the removed gap also
agrees by (1). Since two or more remaining terms identify the
traversal, the removed labels would have to agree, impossible.
The omission count on the reduced interval is no larger. This
finishes the proof.

**OPEN.** The test rules out reproducing the signed second row
of a true block at another address. The integer strip condition
does not yet force its signed second row to recur at another
address. Binary parity alone loses the size of each difference.

## Finite controls

**FINITE-EXACT.** The [checker](../04-computation/experiments/gilbreath_signed_prime_blocks.py)
uses ceiling 1,000. For every consecutive prime block above
three it looks for a different ordered list matching (1),
among consecutive rough lists including 1, in either direction.
All cutoffs from 2 on are covered by the primes up to the ceiling.
The prime list above three is also included as a separate
target. This covers early primes missing at cutoff 31.

* For prime targets the largest length is 12. The block from 137
  through 193 agrees with its reversal.
* For rough targets the largest length is 26. The primes from 11
  through 113 agree with their translate by 840 at cutoff 7.
  The starting block contains all 7-rough integers between 11
  and 113 since the first possible composite is 121. Translation
  by a multiple of 210 preserves the sieve.

Divide each signed row by its positive gcd and use the zero
word for all-zero rows. Exactly the equal keys admit (1).
When a length admits no unequal match, no longer unequal match
is possible by looking at the prefix and suffix. For an
independent check to ceiling 71, compare keys to simultaneous
proportionality after subtracting the first gap, by integer
cross multiplication on every pair. These tests concern
zero omissions. No effective value of \(C\) is inferred.

    python3 -B 04-computation/experiments/gilbreath_signed_prime_blocks.py
    python3 -OB 04-computation/experiments/gilbreath_signed_prime_blocks.py
