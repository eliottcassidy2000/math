# Sharp rounding distance of the balanced palindrome Hamilton code

Take length 2m half-words of weight m with first bit 1, and read H(s rev(s)), or the equivalent count in Euler's balanced chord family with either fixed collar. For m≥3 the smallest separation of exact counts is **3·2^(m−1)−2**, attained only at
```
L01, L10,   L=1 0^(m−1) 1^(m−2).
```
For m=2 the minimum is 2, attained at 1001,1010. For m≤1 there is no pair. Thus the optimum uniform integer rounding radius for m≥3 is 3·2^(m−2)−2, up to transpose. This strengthens [Euler's local error certificate](./chord-palindrome-intercept-robust-binomial-code.md).

## Proof: retain the first expensive increments on the correct side

By the [binary carry law](./chord-disk-palindromic-intercept-binary-monotonicity.md), the count strictly decreases, so it suffices to compare consecutive balanced labels
```
L 0 1^a 0^b   →   L 1 0^(b+1) 1^(a−1),   a≥1, b≥0.
```
Write z for the binary value of L with its leading one removed, and B=2z+1. The prefix has m−a ones, including its leading one, so m−a≥1 and B≥2^(m−a)−1. For an elementary increment with r trailing ones, let y be the input minus 2^(2m−1). Its exact drop is 6 floor(y/2^(r+1))+2+2d, with d the last unchanged bit.

- **a≥2.** Immediately to the right of the pivot, y=B·2^(a+b)+j for j=0,...,2^(a−1)−2 before the target. Exactly 2^(a−2) of these j are even, giving r=0. Charge just their floor terms: the drop is at least 3 B·2^(2a+b−2) ≥ 3·2^(m+a+b−3) ≥ 3·2^(m−1), since B≥2^(m−a−1). No counting of left-side steps is needed.
- **a=1, b≥1.** At the smaller label itself we have y=z·2^(b+2)+2^b, even. Its first elementary drop is at least 6(z·2^(b+1)+2^(b−1))+2 ≥ 6·2^m−16 because z≥2^(m−2)−1. This is strictly above the asserted minimum for m≥3, and above 2 for m=2.
- **a=1, b=0.** The two labels differ by one ordinary increment. The drop is 3B−1+2d with d the last bit of L. Here |L|=2m−2 and its weight is m−1. Minimizing z puts its m−2 free ones in the lowest positions, so B=2^(m−1)−1 and d=1 for m≥3 (d=0 for m=2). Any other B rises by at least two, which cannot be offset by d. The resulting pair is unique.

Both fixed collars add the same terms across the whole balanced fiber. The finite code thus has a sharp uniform radius, not just a pair-specific barrier and not a theorem about arbitrary chord boards.

## Transfer notes

- [Wide-seam small-cut decoder](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/cut-codes/wide-seam-chain-preserves-small-cut-audit.md): counting the expensive elementary cuts on one side of a seam can beat charging the whole interval a uniform rate. No graph expansion is used in the number proof.
- [Antiperiodic orbit multiplicities](./gauss-circle-fixed-prime-antiperiodic-switch-orbits.md): simultaneous sign reversal is likewise an exact quotient, but there is no cyclic relabelling quotient in the palindrome separation.
- [Actual prime span tag clique](./gilbreath-five-span-symbols-actual-prime-clique.md): one true closest pair is enough to obstruct more worst-case noise, once the rest of the comparison graph has been bounded. Here the witness is analytic rather than a finite prime search; the alphabet and physical errors are different.
