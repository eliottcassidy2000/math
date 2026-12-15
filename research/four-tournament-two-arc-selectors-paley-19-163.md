# The two-arc selector: four tournament types, one alternating bit

Start from the [translated square-sum quartet background](https://github.com/eliottcassidy2000/math) and the named-pair clock question. The four-vertex selector is rigid: it uses **opposite** arcs and an odd cross-board. The translated quartet is a literal instance in Paley(19) and Paley(163). Its two independent controls are not available by changing the Paley modulus.

## 1. Classification

The four isomorphism types on four vertices are T (transitive), L (sink plus triangle), R (source plus triangle), and S (strong). Their sorted outdegrees are respectively 0123, 0222, 1113, 1122.

**Adjacent controls cannot select all four.** If both controlled arcs touch v, the triple avoiding v is fixed. If that triple is cyclic, the L and R completions must have v as their sink or source, so differ on all three v-arcs. If it is transitive a→b→c with a→c, the L completion requires v→a,b→v,v→c and the R completion reverses all three. This is incompatible with only two controls.

**Opposite controls select all four iff the cross-block has an odd number of arcs going from the second shore to the first.** This parity is invariant under reordering either two-element shore or exchanging shores. With zero, one, two sharing an endpoint, and two on a matching, the four multisets are respectively TTTT, TLRS, TTSS, SSSS. The three- and four-reversal cases follow by converse. The table can be read off from the four degrees. Thus exactly 8 of 16 exterior orientations on each opposite pair work: 24 selector squares among the 240 two-dimensional faces of the six-arc Boolean cube. In each selector T and S are opposite corners, as are L and R.

## 2. The ±100 quartet and the two CM primes

Let the four increasing labels be 1,3,7,9, or add 100 to all of them. The differences are (2,6,8,4,6,2) in lexicographic arc order. For a Paley prime p>3 with p≡3 mod 4, let chi be the quadratic character and orient x→y when chi(y−x)=+1. Translation preserves every arrow, not just the cross-ratio 9/8.

The three opposite matchings are indexed by their absolute gap pairs (2,2), (6,6), (8,4). Their signs of cross parity, computed by the product of the four directed cross characters, are
```
(2,2): chi(2);    (6,6): −chi(2);    (8,4): +1.
```
For (6,6) one of the four differences is read backwards, and for (8,4) two are; chi(−1)=−1. Consequently each Paley prime has exactly one selector: gap 2 when chi(2)=−1 and gap 6 otherwise. In particular 19 and 163 are both 19 mod 24; chi(2)=−1 and chi(3)=−1 at both. They give the *same labelled transitive board*, outdegrees (1,3,0,2), and separately flipping the two gap-2 arcs gives T,L,R,S in the order neither, first only, second only, both. In an unedited Paley board equal-gap arcs have the same directed sign, so the two single-control states are not obtained by changing the prime alone.

The analytic coincidence has a separate test. For d=19,163 the CM values are −96³ and −640320³; see the [singular-modulus table](https://kaltofen.math.ncsu.edu/bibliography/91/KaYui91.pdf#page=19) and [Gross–Zagier](https://www.degruyterbrill.com/document/doi/10.1515/crll.1985.355.191/html). Set N=744−j((1+i√d)/2). Substituting q=−exp(−π√d) into j=q^(-1)+744+196884q+… gives N=exp(π√d)+196884 exp(−π√d)+O(exp(−2π√d)). Thus log(N)/√d overestimates π at leading order, by 196884/(√d N²); subtract that term to get error O(N^(−3)/√d). The [eta-product normalization](https://dlmf.nist.gov/23.15) gives eta^(-2) leading exponent −1/12, while [eta^24 contributes](https://dlmf.nist.gov/23.19) the order-one factor underlying the j pole. Neither is the nine-clock probability 1/12. Also the two quadratic fields agree at 2 and 3 (both inert), but separate at 5 (split for −19, inert for −163). This shows explicitly where the shared low-prime stencil stops; it cannot explain the CM precision on its own.

## 3. A pair clock with the entire TV gap in one bit

On the two selector switches, flip a uniformly chosen controlled arc, then with probability 1/4 flip another uniformly chosen controlled arc (the second may equal the first). The move probabilities for no change, first only, second only, both are (1,3,3,1)/8. The two named single-arc characters have eigenvalue zero; the pair-parity character has eigenvalue −1/2. Starting at any corner, after t≥1 rounds the distance from uniform is exactly 2^(−t−1), and the single test “L or R?” attains it with alternating signed bias. This reproduces the invisible one-factor marginals plus a persistent alternating pair signal, in a separate finite model. It neither identifies the two return permutations nor transfers the duration-averaged 1/12.

## 4. Two substitutions, and what they do to Chan–Pak counts

H(T),H(L),H(R),H(S) = 1,3,3,5 for directed Hamilton paths. With several independent blocks in transitive order all paths must traverse the blocks in that order, so the ordinary count multiplies. In this family an arbitrary number of L/R choices is invisible to that count. For a substitution that leaves the multiplicative family, put one selector Q and two singletons into a cyclic triangle Q→b→c→Q. There are 3H(Q) paths with Q contiguous; a split Q then has to appear as Q_part1,b,c,Q_part2. Each ordering of Q with no backwards adjacency admits three cuts, and one with precisely one backwards adjacency admits just its broken cut. Reversing an ordering exchanges zero with three backwards adjacencies and one with two, so the number with exactly one is 12−H(Q). Hence the six-vertex wrapper has 5H(Q)+12 paths: 17,27,27,37, with 17 and 37 prime. Ordered and cyclic substitutions are a way to propagate local selectors at larger sizes, in the spirit of recursive toothpick families. They do not preserve the geometry or counts of the literal toothpick sequence, and there is no general Chan–Pak or 19/163 realization conclusion here.
