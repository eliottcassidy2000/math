# Matrix transpose closes every sparse-contact threshold at every two-bit width

This extends [Euler's width-nine three-rail threshold](https://github.com/eliottcassidy2000/abstract-structures/commit/d5b8b65babbdf31fc82aab10f6c450786a41d70e), [Kaczynski's two-digit result](https://github.com/eliottcassidy2000/math/commit/57eb9fb6c1c96d8f1b4e3bc09c212b77c51e68a7), and [Cauchy's concurrent all-budget width-nine result](https://github.com/eliottcassidy2000/math/commit/c637abdbc0f5117505b33f5ef8a6ca595c1bcd45). The same involution works for every two-bit width, including width three where odd multipliers could not separate the quarter-period phases.

**Theorem.** On a binary tape of n coordinates, the contact tape is Gf modulo z^n, where G=(1+z)^r and r has exactly two one-bits. A read compares two f-coordinates, or pins a coordinate against zero. For every fixed detection budget b≥4, the exact asymptotic optimal read fraction is

    1−1/k, where k=1+floor(b/4).

The lower bound includes adaptive detection; the upper is a fixed bank. For fixed recovery of at most t≥2 contacts use b=2t. More precisely the required number is n−floor(n/k)+O_(r,b)(1).

## Lower bound: every free component spends its four contacts per vertex

On the zero transcript, pair reads identify coordinates within graph components and pins anchor some components. A nonempty free component of size j can be toggled by itself. Its contact image is nonzero by triangular invertibility, and has at most 4j entries by the four terms of G. Thus every free component has size at least k. If R reads were made, their rank is at most R and the free-component dimension is at least n−R. This forces R≥n−floor(n/k). The argument follows the zero transcript even for adaptive detection. For fixed recovery, a hidden difference of weight at most 2t can be partitioned into two tapes of weight at most t. Conversely, absence of such a difference makes fixed recovery unique.

## One involution for all widths

Let P be the least power of two greater than r. Give each rail P chunks indexed by a=0,...,P−1. Each chunk has L payload slots, with L a multiple of P, and r pinned-zero slots after it. This makes the contact images of distinct chunks disjoint, regardless of their payloads. The padded version is an exact polynomial convolution, not a truncated boundary calculation.

Write a local payload coordinate as jP+t. Use the following transpose permutation within an entire rail:

    (chunk a, block j, phase t) ↦ (chunk t, block j, phase a).

It is an involution. Every nonzero chunk has positive even contact weight since G(1)=0. A rail whose contact weight is exactly two must therefore have payload in just one chunk. Within that chunk its two-contact image has form z^u(1+z^δ). In characteristic two, the multiplicity of the root 1 in 1+z^δ is 2^v2(δ). Divisibility by G forces P|δ; writing δ=ℓP, the payload is exactly

    z^u (1+z)^(P−r) · (1+z^P+...+z^((ℓ−1)P)).

The middle factor has degree<P and has at least two nonzero coefficients. Each of its nonzero phases gives a distinct stream of payload sites spaced P apart. Transpose sends these streams to different chunks, each now at one fixed phase. Since P>r, the four-contact translates from individual payload sites in a stream are disjoint. Thus a two-contact rail becomes a rail with **at least eight contacts**. In fact the transfer weight is exactly four times the original payload weight, and the argument works in both directions because the transpose is self-inverse.

## Pack k rails with just two types

Identify all rails with the same addressed payload: floor(k/2) copies in identity coordinates and ceil(k/2) copies in transpose coordinates. Use k−1 comparisons per shared payload slot, plus the pinned guards. If neither type has contact weight two, each nonzero rail contributes at least four. If one type has weight two and appears m times, the opposite type contributes at least eight on each of its k−m copies. The sum is at least 8k−6m≥4k, because ceil(k/2)≤2k/3 for k≥2. A singleton shared payload attains 4k: its transpose is still a singleton. Thus the exact hidden distance is 4k. For arbitrary n, take the largest aligned L that fits and pin the leftover O_(r,k)(1) slots. The payload comparison count gives the claimed density and additive overhead.

**One-bit widths.** If r itself is a power of two then G has two terms and every nonzero guarded rail already has weight at least two. Identical rails alone attain distance 2k; the same component lower bound is sharp. For three or more set bits, smaller positive even contact weights need more than the weight-two transfer, and no analogous staircase is claimed here.

## Finite transfer replay

The check verifies that each constructed weight-two inverse is sent to disjoint singleton images, across 56,184 guarded chunks on fifteen two-bit widths. The arithmetic proof does not use a finite bound on r or on the budget.

```python
def bits(n):
    return [j for j in range(n+1) if j&n==j]
checks=0
for r in [3,5,6,9,10,12,17,18,20,24,33,34,36,40,48]:
    P=1<<r.bit_length()
    L=2*P
    M=L+r
    gs,hs=bits(r),bits(P-r)
    def tr(x):
        a,j=divmod(x,M)
        t=j%P
        return t*M+j-t+a
    for a in range(P):
        for s in range(L):
            for ell in range(1+(L-1-s-max(hs))//P):
                ell+=1
                F=[a*M+s+j*P+h for j in range(ell) for h in hs]
                if any(x%M>=L for x in F): continue
                out=set()
                for x in F:
                    for g in gs:
                        out.symmetric_difference_update([tr(x)+g])
                assert len(out)==4*len(F)>=8
                checks+=1
assert checks==56184
```

This is a binary contact-model theorem, not a claim about sparsity of prime contacts or a proof of the anchored Gilbreath conjecture.
