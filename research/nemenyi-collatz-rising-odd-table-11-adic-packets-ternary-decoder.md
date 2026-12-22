# Rising Collatz blocks: odd-table collision towers versus exact ternary decoding

2026-12-22. Exact local obstruction, not a proof of Collatz or a global period theorem.

Use the shortcut T(x)=x/2 for even x, (3x+1)/2 for odd x. There are exactly two length-four parity words with three odd marks for which every cumulative slope is >1: A=1110, B=1101. (The other two begin with 0 or 10.) Their maps are (27x+19)/16 and (27x+23)/16. Every prefix of either rises above its positive block start. All concatenations of these two blocks are realized by one residue class of positive starting integers modulo 16^m, by solving the affine integrality congruence; equivalently the standard finite parity-vector bijection (see [Bernstein–Lagarias](https://websites.umich.edu/lagarias/doc/bernstein.pdf)). Thus the rising trajectories here are genuine integer trajectories, not independent unconstrained affine choices.

## Two incompatible readings of the same carry

Write the block letters in reverse time order, digits b_i=0 or 1, i=0,...,m-1. Set q=27/16. The endpoint is

    T^(4m)(x) = q^m x + (1/16) sum_i q^i (19+4b_i).

The difference of translations for two words is (1/4)P(q), where P(X)=sum_i (b_i-c_i)X^i. Equal B-count means P(1)=0. The actual endpoints also have the start difference q^m(x-y).

For every distinct word pair, if i is the smallest index where b_i differs from c_i, the difference of endpoints has **exact 3-adic valuation 3i**, for every choice of their legitimate integer starts. The coefficient at index i is a 3-adic unit; each later term gains at least three powers of 3, and the start difference contains 3^(3m). Hence the two endpoint integers cannot coincide, even with arbitrary choices of starts. Modulo 3^j there are precisely 2^min(m,ceil(j/3)) endpoint classes, each of the same number of words, with j=0 interpreted as no information. Precision 3m-2 is both necessary and sufficient to decode every word from its endpoint, with no start known.

In contrast, q is 1 modulo 11. If x and y have equal residues modulo 11^h, equality of endpoints modulo 11^h is equivalent to P(q)=0 modulo 11^h. Each parity constraint on a starting integer can be combined with any fixed residue modulo 11^h by CRT. This remains an actual positive integer construction. On the signed table pages of size 4u+s, fixed sign s=±1, reading the page size modulo an odd M is equivalent to reading u modulo M. Thus this is a loss theorem for the *endpoint page residue*, not for the complete marked modular multiplication table with its quotient carry.

## Infinite packets and first collision lengths

For h>=1, the Thue–Morse polynomial P_h=product_{j=0}^{h-1}(1-X^(2^j)) is a balanced sign word of length 2^h. At q=27/16 each factor has exactly one factor of 11 (odd-prime lifting, since 11 does not divide 2^j). Hence v_11(P_h(q))=h, exactly. The two words agree on the endpoint modulo 11^h but not 11^(h+1) when comparing their affine translations. (Actual start differences may additionally cancel at 11^(h+1); choose the same start residue at that finer precision to enforce the separation.) Their entire paths ascend, yet no endpoint of the same length can coincide as an integer. Each packet independently selects one of the two words. For r packets, choose all starts in one common 11^h residue and their respective binary parity classes. The 2^r genuinely distinct words share the observed residue at *every packet boundary*, never the true terminal integer. All words have identical numbers of both blocks.

The short packet length m(h) is the least degree+1 of a nonzero polynomial with coefficients -1,0,1, P(1)=0 and P(27/16)=0 mod 11^h. Exact integer meet-in-the-middle gives:

| h | m(h) | signed coefficients, earliest exponent first | v11(P(q)) | order at X=1 |
|---:|---:|---|---:|---:|
| 1 | 2 | +- | 1 | 1 |
| 2 | 4 | +--+ | 2 | 2 |
| 3 | 7 | --0-+++ | 3 | 1 |
| 4 | 10 | ++0-00000- | 4 | 1 |
| 5 | 11 | +0--+0000-+ | 5 | 2 |
| 6 | 15 | -0++00--++-00-+ | 6 | 3 |
| 7 | 16 | --+-++0+-0+00+-- | 7 | 2 |
| 8 | 19 | ++++00+-0--+-0-0--+ | 8 | 1 |
| 9 | 20 | +00++-0-+00-0+---+-+ | 9 | 1 |
| 10 | 21 | ++--++0+000---++-+0-- | 10 | 1 |

In particular the first h=10 observer collision needs only 21 blocks, not 1024, and has merely a *simple* root at 1: deep prime-power agreement is not the same as high-order jet agreement. The exact minimum is also bounded above for every h by any m with binom(m,floor(m/2))>11^h, by pigeonholing fixed-weight subset sums. So m(h)<=h log2(11)+O(log h). A lower bound follows from the nonzero integer sum after clearing 16^(m-1): absolute value at most (27^m-16^m)/11, which must be >=11^h. These are terminal observer collisions, not smaller-rival joins.

Replay (Python 3; exhaustive lower bound is verified by testing length m-1, since shorter words pad by zeros). The two halves store the pair (modular value, weight difference); all signed choices are allowed, and for each key a nonzero representative takes precedence over the zero vector.

```python
from itertools import product
def witness(m,h):
    M=11**h
    q=27*pow(16,-1,M)%M
    a=[pow(q,i,M) for i in range(m)]
    l=m//2
    D={}
    for z in product((-1,0,1), repeat=l):
        key=(sum(x*y for x,y in zip(z,a))%M,sum(z))
        if key not in D or any(z): D[key]=z
    for z in product((-1,0,1), repeat=m-l):
        key=(-sum(x*y for x,y in zip(z,a[l:]))%M,-sum(z))
        if key in D and (any(z) or any(D[key])):
            return D[key]+z
for h,m in enumerate([2,4,7,10,11,15,16,19,20,21],1):
    assert witness(m-1,h) is None
    assert witness(m,h) is not None
```

## Structural dictionary

* [Integer multipartite book gluing](https://github.com/eliottcassidy2000/math/commit/b326b29cec21a6a97ca85d311cd5b0c58dc959ac): fixed-weight and higher moments discard the actual ordered support, just as equal block counts discard the placement of affine constants.
* [Fermat lonely chords and signed polynomials](https://github.com/eliottcassidy2000/math/commit/03f3ce6434009a55c83bc99eaaf498c11d6226ab): the identical product that controls powers-of-two circular distances supplies exact 11-adic depth here, after replacing the evaluation point 2 by 27/16.
* [Tournament two-deletion fixed-point decoder](https://github.com/eliottcassidy2000/math/commit/ee99e85d7c0b76015b346202392fe7348b956b86): a named seam's order of vanishing controls when a forgotten edge becomes visible; the signed block polynomial is the precise analogous transfer, with the ternary endpoint identifying the first differing seam without the original starting state.
* [Integral Jordan finite-prime Smith quantiles](https://github.com/eliottcassidy2000/math/commit/8fc03a2c2c362224728106e0f91a68acb6705b23): the observer needs to distinguish intrinsic jet depth from numerical valuation at a nonzero specialization, not just measure the latter. Here v_11 reaches ten already with first jet depth. Exact mod-3 recognition of the reverse block register does not supply the global archimedean height bound needed for descent.
