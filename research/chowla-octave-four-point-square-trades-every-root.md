# Four-point square trades in every named Chowla root

The [Pell separation benchmark](https://github.com/eliottcassidy2000/abstract-structures/blob/91cd60e9e4880ab890e471ec6a12776ca5c38134/abstract-concepts/pell-squareclass-separation-and-random-named-root-chowla.md) gives pairwise orthogonality for completely multiplicative random signs in an octave. It upgrades to **three-wise independence**, but not four-wise independence, even inside any prescribed named root progression. This does not defeat the second-moment bound or establish anything about cancellation of the deterministic Liouville sum.

Let f take independent fair prime signs, extended completely multiplicatively, and Y_n=f(n(n+2)) for odd n. Every single Y_n is centered, and every distinct pair in an octave is orthogonal by the Pell benchmark. For any odd number of distinct odd starts, their product of n(n+2) is 3 mod 4 and cannot be a square. All odd joint moments therefore vanish. These are all nonempty moments of order at most three; Walsh inversion gives three-wise independence.

## A four-cycle makes an exact quartet

Fix odd q and any residue r mod q with q|r(r+2). Choose two left endpoint labels 0,4q and two right endpoint labels 28q+2,36q+2. For each of the four edges from left a_i to right b_i, set d_i=(b_i−a_i)/2. The four d_i are 12q+1,14q+1,16q+1,18q+1, in some order. They are all odd and coprime to q. They are pairwise coprime: a common prime must divide the difference of their coefficients, hence must be 2 or 3; only the extreme pair has coefficient difference divisible by 3, and both extreme factors are 1 mod 3.

By CRT choose t odd, t≡r+2 mod q, and t≡a_i mod d_i for each i. This is one progression modulo L=2q ∏d_i. Define

    n_i = (t−a_i)/d_i − 2.

All four n_i are odd and n_i≡r mod q, because a_i≡0 and d_i≡1 mod q. For large t their different slopes make them distinct. Most importantly,

    ∏[n_i(n_i+2)] = ∏[(t−a_i)(t−b_i)/d_i²]
                  = [(t)(t−4q)(t−28q−2)(t−36q−2) / ∏d_i]².

Each endpoint occurs twice. The right side is a rational square and the left side an integer, so it is an integer square. The product ∏Y_(n_i) is consequently always +1, for both random completely multiplicative signs and deterministic Liouville.

For fixed q and all sufficiently large X, the t-window putting all four starts in (X,2X] has length (6q+1)X−8q. Indeed the largest lower bound for t is the edge with d_i=18q+1 and a_i=0; the smallest upper bound is the edge with d_i=12q+1 and a_i=4q. This gives (6q+1)X/L+O(1) distinct quartets from this one construction in each octave and named root. Distinct t give distinct largest starts in this range. In particular the count is of order X/q⁴ when X is sufficiently large compared with q⁴. A sample at q=15, r=3, t=123048079805 yields starts 583166253, 679823643, 454051953, 510572943, all in the same octave starting at 400 million. Integer CRT/product replays also passed at q=1,3,35, with multiple t per progression.

## What transfers

The Gaussian/independent-site shortcut at fourth order would omit these positive terms. The exact fourth moment of a sum of M signs in one named root is 3M²−2M plus 24 times the number of distinct four-start square trades. All quartets counted here contribute positively but do not by themselves determine the leading fourth moment. The second moment still counts just the diagonal; none of the four-point parity identities asserts that the deterministic two-point Liouville sum cancels. In particular, the quartet is not the equally spaced two-start off-diagonal test in the [fourfold octave-energy reduction](https://github.com/eliottcassidy2000/math/blob/36a28fadfdfb3c5b822020e03f8ad47a7e8d2b3b/research/twin-chowla-balanced-roots-fourfold-octave-energy.md).

Three archival moves: [reciprocal exterior budgets](https://github.com/eliottcassidy2000/math/commit/d29d2ad7f83a550906e587a2f16651c78b4ff212) suggest retaining a joint certificate after a lower-rank test passes; [adaptive parity pivots](https://github.com/eliottcassidy2000/math/commit/d713b1fb99d4d1a55d80926f686684ea7a86455f) suggest an exact binary dependency rather than a count of apparent overlaps; [coherence versus cost](https://github.com/eliottcassidy2000/math/commit/9f052ff5326c397f2ad4acab752b682d805f5923) supplies the repeated-face square as a useful model for canceling endpoints. Here the actual cancellation is the multiplicity-two identity on a bipartite four-cycle.
