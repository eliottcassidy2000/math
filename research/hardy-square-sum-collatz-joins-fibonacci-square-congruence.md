# Longer two-arm Collatz certificates on square-sum graphs

The [previous word-pair count](https://github.com/eliottcassidy2000/math/blob/07a94f16bcc4b5ca405c321ffc8776816bab2be3/research/chorded-gauss-cap-one-apex-hamilton-and-long-collatz-joins.md) treats all word pairs as possible and all square totals separately. Two exact filters improve its exponent. Let N(R,L) count square-sum edges in [R] admitting a numerical meeting within L total signed shortcut steps, with arbitrary signs on the two arms and no bound on meeting height. Put φ=(1+√5)/2 and μ=1/4+(log₂φ)/2. For every η>0,
```
N(R,L) ≪_η (L+1)^2 [ sqrt(R)·2^((μ+η)L) + 2^((1+η)L) ] .
```
Hence all but o(R) edges of any spanning square-sum path need more than **(0.837351284…−ε) log₂ R** total steps to meet. The exact coefficient is 1/(2μ). On a cap with ≍R^(3/2) square-sum edges the same argument gives a vanishing short-join fraction through (3/2−ε)log₂ R. This is a short-certificate obstruction, not a stopping-time theorem or proof that any meeting exists.

## Compatible inverse words

For a fixed rail and landing m, the even inverse is 2m. The odd inverse is (2m−s)/3 when integral. After k even inverses the odd inverse can be legal at exactly one parity of k if 3∤m; if 3|m it never occurs. In r inverse steps there is the all-even word, plus words whose first odd inverse follows an allowed k<r. A uniform bound is F_(r+2), with F_0=0, F_1=1: for k even the recurrence bound is 1+F_(r+1)+F_(r−1)+…=F_(r+2), and the k-odd terms are no larger by monotonicity. This bounds branching without claiming it is attained.

For a word of length l with a odds and carry C the landing equation is 2^l m=3^a x+C. Its landings have one residue modulo 3^a. Conversely any sufficiently large positive m in that residue realizes the word. The full x is integral; its parity is forced by C mod 2, and peeling the first forward step repeats this argument for the remaining word. If two words are compatible, their landing residues agree at the shorter precision. Fix the word with at least as many odd steps, then choose one sufficiently large positive m in its class. Every compatible word on the other rail with no more odds is realized at that m; the list is finite so a common size suffices. At arm lengths l,r there are therefore at most 2^l F_(r+2)+2^r F_(l+2) ≪ 2^M φ^m compatible pairs, where M=max(l,r), m=min(l,r). Signs are fixed separately in this count.

## The square totals lie on a progression

A shared landing advances in steps of 3^max(a,b), so the endpoint sum lies on a progression of step D=2^l 3^(max(a,b)−a)+2^r 3^(max(a,b)−b) ≥ 2^M. Also D≤2^(l+r+1)3^(l+r). At most one pair occurs per total, by strict increase in the shared landing.

Solutions to k²≡c mod D belong to at most 4·2^ω(D) residue classes of a modulus Q≥√D. At p^e, when c≡0 the root is a multiple of p^ceil(e/2); otherwise v_p(c) has to be even, say 2v<e. Remove p^v from k and apply the at-most-two unit root bound at odd p, or at most four at 2, modulo p^(e−2v). The resulting classes of k have period p^(e−v)≥p^(e/2). CRT combines these periods. The elementary bound 2^ω(D)=O_δ(D^δ) follows by absorbing a factor two at every sufficiently large prime into p^δ. Thus among k≤√(2R) there are O_η(2^(η(l+r))(1+√R·2^(−M/2))) possibilities per pair of words.

Multiplying the filters, the square-root term has exponent M/2+m log₂φ, maximized at balanced arm lengths because log₂φ>1/2. Its maximum is μ(l+r). The other term is at most 2^(l+r). Summing over at most (L+1)^2 lengths and four sign pairs gives the bound. The two filters answer different questions: the first constrains landing addresses, the second constrains square totals for that very same compatible pair. This is the marked-information distinction in the [chord CRT pairing repair](https://github.com/eliottcassidy2000/math/blob/20f620f9b2db96d87354e7e4f7f29f682cc9d36b/research/hardy-circle-chord-crt-pairing-bit-not-carry-parity.md), not the same construction.
