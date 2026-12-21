# A dyadic copy seam forces exponential exact language width

This tests the scope of the [dynamic single-vertex split](https://github.com/eliottcassidy2000/math/blob/f4274594106a7bd766eb93ea14a3286310af884a/research/gilbreath-single-vertex-language-cut-exact-dynamic-factorization.md), using the [atlas's wired exact-sum obstruction](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/kaczynski-observation-gluing-atlas.md) and the dyadic Pascal carrier. Complementary to the exact semantic split tests of [Riemann](https://github.com/eliottcassidy2000/math/blob/b807fdb07a018ac0cbc23b973c20115eee0c0723/research/riemann-gilbreath-semantic-language-splits-beyond-single-nodes.md), [Neményi](https://github.com/eliottcassidy2000/math/blob/e944441544de103a928aaa1a2eb7ee2f921a6684/research/nemenyi-gilbreath-anchored-antichain-language-splits.md) and [Weil](https://github.com/eliottcassidy2000/math/blob/e3942848b789a48a441ff4966f7efb7ca8d214f2/research/weil-gilbreath-multi-vertex-wheel-language-split-count.md), this construction bounds the width of every exact cut representation, independently of structural minimization. It does not contradict the finite wheel certificates on actual data, including the [2909 replay](https://github.com/eliottcassidy2000/math/blob/88e8713d75e6bdc35cc52cc457f699cb9d5130c3/research/gilbreath-two-anchor-wheel-2909-narrower-windows.md).

## Construction

Let a=2^s, s>=1, and K=a/2. Fix any finite odd-prime wheel and put P equal to its odd squarefree product (P=1 for the empty wheel). Start at an odd integer n=1 mod 2P. Use 3a successive positive half-gaps
```
              P^a ;  P(1+2w_1),...,P(1+2w_a) ; P^a
              w in {0,1}^a, wt(w)=K .
```
Here P^a denotes a word of a copies of P, not a power. Every candidate location passes the wheel: it is 1 modulo every wheel prime. The entire indexed mod-4 ending tape alternates identically and the final anchor n+2P(3a+2K) is fixed. Both fringes are fixed exactly. These are formal gap tapes, not exhibited consecutive prime runs.

Let D be adjacent absolute difference. For t>=1, D^t of this tape is 2P times the t-th binary difference of 0^a w 0^a. On a binary tape absolute difference equals XOR. At dyadic depth a, (1+z)^a=1+z^a in F2[z], so the row is exactly 2P times ww. If layer a in a prefix/suffix cover of this row had fewer than binomial(a,K) states, some rectangle would contain two diagonal pairs (w,w),(v,v). It would then contain a forbidden mixed pair (w,v). Conversely one rectangle per word realizes the cut exactly. This is both the minimum layered nondeterministic width at the cut and the real and Boolean rank of its compatibility matrix. The row is already binary after normalization, proving that bounded height alone does not explain exact language compression.

## The lower bound survives additional wheel completions

Keep the fringe gaps P, the same indexed mod-4 endings, and the endpoint anchors, but now permit arbitrary wheel-clean middle values compatible with those marks. All raw half-gaps h_i are odd, so x_i=(h_i-1)/2 is integral. From row 1 onward D^t(h)/2=D^t(x). Read that normalized row modulo 2. At depth a the parity row still reads ww (now w denotes the middle parity XOR the common fringe parity). The original witnesses have parity w because P is odd. Thus any cross-splice of two original *numerical* witness words with different w is still impossible, even with extra permitted completions, and the same width lower bound holds. In fact the fringes need only agree in their normalized parities pairwise, not in magnitude. This is a seam obstruction for a class of marked input panels, not a lower bound on width for the particular two-anchor prime panel.

## Half a dyadic block later

Write a=2m and split w=x y into halves of length m. At depth a+m the normalized row is zzz, where z=x XOR y, since m too is a power of 2. The possible z are exactly all words of weight congruent to m modulo 2. Indeed the differing positions contribute wt(z) to the total wt(x)+wt(y); choose (m-wt(z))/2 of the other positions to be equal ones and the rest equal zeros. Thus the exact minimum width at either copy boundary in the original capped model, and the lower bound in the enlarged model, is 2^(m-1). The proof in the enlarged model again uses parity copying, now after the extra depth m. The exponential seam survives a further a/2 rows, even though the exact arithmetic takes place on only two normalized heights in the witness family.

For a=8,16,32,64, the exact first widths are 70, 12870, 601080390, 1832624140942590534, and the later widths are 8,128,32768,2147483648. An exact replay enumeration for a<=16 simply loops over weight-a/2 middle words, does adjacent integer absolute differences, and checks the distinct rows at a and 3a/2 against the formulas.

## Consequence for prime certification

Carrier: the exact row language; mark: named left/right anchors, fringe slots and the mod-4 word; move: fold to a Lucas cut; surviving invariant: equality of opposite parts of the normalized row; forgotten object: the seed itself, which is not required to certify the equality. Neither a singleton cut nor a subexponential width bound can be deduced just from a fixed finite wheel, fixed endings, fixed anchors, and bounded normalized height, even with exact fringe data. The prime proof still needs information that rules out the free interior witness family. Next test: at Euler's 2909 panel, bound witnessed crossing matches using actual middle feasibility instead of trying to prove a universal width theorem.
