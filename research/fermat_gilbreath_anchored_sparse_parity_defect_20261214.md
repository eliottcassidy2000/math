# Sparse opposite-edge defects at the actual prime-3 entrance

**Exact finite census.** Among the 5,761,453 nonempty half-gap prefixes starting at prime 3 and ending below 100,000,000, none has exactly one odd difference between its two edge-driver words, at any depth. After endpoint 79, every prefix in that census has **at least seven** odd differences. There are exactly three prefixes with no odd differences, ending at 5, 7, and 31. The width-nine packet ending at 31 still has the known nonzero *even* difference at depth 1; this is not a claim of exact integer equality. [Linear-sieve and exact sparse replay](https://github.com/eliottcassidy2000/math/blob/d4b55f175888ae2063b7e69a2c0883bd78798fa4/research/fermat_gilbreath_anchored_sparse_parity_defect_20261214.js).

## Peel Lucas columns instead of building each triangle

Let a_j be the first n half-gap parity bits, indexed from zero. Put D_j=a_j+a_(n−1−j) in F₂, and let E_i be the parity of the difference between the two edge readings at depth i. Reducing an absolute difference gives addition, hence E_i=Σ_(j≤i) binom(i,j)D_j in F₂. The lower-triangular Pascal operator is its own inverse in characteristic two (the intermediate binomial sum is binom(i,j)2^(i−j)). Therefore
```
D_j = XOR_(d in support(E)) 1[(j & d)=d].
```
The column for depth d vanishes before d and is one at d. Scan the reflected raw tape from the outside index 0 toward the far end. The first unexplained bit j is the next edge-defect depth: add its Lucas column, and continue. If a (k+1)st depth is found, reject the hypothesis of at most k defects immediately. The replay uses this criterion with k=6, not a probabilistic checksum and not a claimed subquadratic worst-case bound. It made 81,349,699 raw-coordinate comparisons. Independent small exact checks compare against explicit two-edge binary triangles on all 8,190 binary inputs of lengths 1–12.

| Weight of E | Number of passing widths | Largest endpoint |
|---:|---:|---:|
| 0 | 3 | 31 |
| 1 | 0 | — |
| 2 | 2 | 13 |
| 3 | 1 | 37 |
| 4 | 4 | 47 |
| 5 | 3 | 79 |
| 6 | 3 | 67 |

With an exact terminal twin, the only widths n≥3 in this census with at most six defects are n=4,6,9,12, ending at primes 13,19,31,43. The last three larger endpoint records without a twin do not enter the common-initial-driver test. This extends the [compulsory depth-one mismatch and width-nine near-match](https://github.com/eliottcassidy2000/math/commit/1a6343259f0fcd0e30ec6edefb86032634b1f889) without claiming an infinite prime bound. It also remains distinct from [oriented mod-4 carries](https://github.com/eliottcassidy2000/math/commit/b9cbf624a1d5c9ca92b0005edf3eaeeae3418057), which detect a mismatch that parity alone cannot see.

## A single odd defect at any prescribed depth is a twisted palindrome

For d≥1 put P=2^(1+floor(log₂ d)). A one-defect parity word at depth d can exist on an arbitrary binary tape of width n **exactly** when n>d and
```
n ≡ d (mod P)       if d ≠ P−1;
n ≡ d (mod 2P)      if d = P−1.
```
At d=0 the condition is simply that n be even (an anti-palindrome). The congruences describe *possibility over tapes*; on a named tape check the palindrome described below.

Proof: its reflected defect must be the Lucas bit-mask D_j=1[(j & d)=d]. Since the first d entries are zero but D_d=1, reflection forces n≥2d+1>P. The mask has exact period P: it vanishes on the first half, is nonzero on the second, and any proper period of the cyclic mask would divide P/2. On residues the reflection j↦d−1−j preserves the mask, since the support is d+u for submasks u of P−1−d, and reflection complements the free bits. Any other reflection composing with this one would give a translation period. Thus n−1≡d−1 mod P. If d is even there is no fixed reflection site. If d is odd, the possible center residues are floor(d/2) and floor(d/2)+P/2. The former doesn't contain the high bit of d; the latter contains d iff every 1 bit of d below the high bit is followed by a 1 one position higher. Since d is odd, this is precisely d=P−1. For that case n=d+kP gives center congruent to P−1 when k is odd, forbidden, and to P/2−1 when k is even, allowed. These are all constraints: for each reflection pair freely choose one raw bit, then choose the other to have the required XOR. The admissibility formula was independently matched against 180,300 (n,d) pairs through n=600.

For each allowed length class, one periodic twist turns the test into an ordinary palindrome. Use modulus P except in the all-ones case, when use 2P. In each reflection pair of residues set one twist bit to zero and the other to D_j; fixed residues have zero defect, so the definition is consistent. XOR the twist off a_j before testing symmetry. The d=1 twist can be taken as the period-four word 0011, recovering Lagrange’s n≡1 mod 4 condition. In particular every dyadic scale of possible d contributes at most one depth for a fixed width n.

## A fixed menu of exact defect patterns cannot cover the actual anchor

If widths n<m have the **same first n edge defect bits**, inverse Pascal makes their reflected raw differences agree at each j<n. Cancel their common left bit a_j. It follows that the raw word of length m has period m−n: its first n and last n bits coincide. This extends the [border method for shallow suffixes](https://github.com/eliottcassidy2000/math/commit/cca090bac9d72dac358256609a7e0a156073e872) to an arbitrary prescribed complete mismatch template, including nonzero defects.

The raw parity prefix through 100,000,000 has longest proper border four, checked by the usual prefix-function recurrence; so two later orders using the same template must be at least **5,761,449 widths apart**. Unconditionally, [Shiu’s congruent prime strings](https://academic.oup.com/jlms/article-abstract/61/2/359/870705) give arbitrarily long zero runs in this raw parity tape: a same-mod-4 run of L+1 consecutive primes contributes L zeros. The fixed tape also has ones. After a prefix contains such a run and one opposite bit, it cannot have any period at most L, since the run covers every class mod that period. Hence each exact template has gaps tending to infinity, and any **fixed finite menu** of padded templates covers a zero-density set of widths. This does not apply to defects whose positions or number are allowed to vary without bound, and does not rule out Gilbreath.
