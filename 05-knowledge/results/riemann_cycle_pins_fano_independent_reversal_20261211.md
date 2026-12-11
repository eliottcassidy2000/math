# The Fano exception when the cycle sign may reverse independently

For the cyclic-support palette chart, the original dihedral action has reflection reverse the cyclic signs. In that model [two pins suffice off powers of two](https://github.com/eliottcassidy2000/math/commit/6a91ea0252cdee83f2890b906e262df7ba38f6b7), and the three-pin obstruction holds at all lengths. Now separate reflection from sign reversal: allow a global sign flip regardless of whether the positions are reflected. Its universal capacity has a genuine new exception:
```
capacity 1 for powers of two,
capacity 3 if 7 divides the length,
capacity 2 otherwise.
```
More precisely the triples that cannot be made nonmonochromatic on **all** their translates and reflected translates are exactly the Fano difference triples contained in a coset of the order-seven subgroup. This is a different action, not a correction to the original palette capacity.

## Classification of strong avoidance

Let the three positions be a,b,c in Z/m. Divide their differences by g=gcd(m,b−a,c−a) inside each coset of the subgroup they generate. The reduced period M=m/g has no prime dividing all three differences. Coloring each coset by the same quotient rule preserves containment and reflection tests. If M is even, parity separates the triple, since at least one difference is odd.

For odd M, if any pair difference is a unit, use the interval-spread lemma below. Otherwise look at the reductions modulo prime divisors of M. If all three are distinct modulo some p≠7, use that prime quotient. If all are distinct modulo 7 and some other prime q divides M, choose a noncollapsed pair modulo q; its difference is a unit modulo 7q and the quotient retains all three points. If no prime keeps all three distinct, each has one equal pair (not all equal, by the common-divisor normalization). Two different equal pairs must occur, since otherwise either of the other pair differences is a unit modulo M. Project to the product of those two primes: the previously unequal third pair now has unit separation and the three images are distinct. Thus all cases have an odd unit-pair quotient, with an exceptional quotient of order seven needed only when M itself is seven.

For the interval lemma normalize a unit pair to 0,1 and the third label to 2≤k≤h+1 by reflection about 1/2, writing M=2h+1. A multiplier 1≤t≤h with h<kt mod M≤h+t places all three gaps at most h, so no translate or reflected translate lies in either color interval (of lengths h and h+1). Pull back the color through multiplication by t; it need not be a unit. Explicit choices from the unit-gap argument: if k is even take t=h; if h≥k(k−1) take t=floor(h/k)+1. Otherwise k is odd; let A=(M−k)/2, s=floor(A/k)+1 and R=ks−A. The first trial t=h−s works whenever s+1≤R≤h; otherwise with R≤s try t=h−s−1, which works whenever k+s≤h. In the interior k≤h−1 and h≥5 this last inequality holds: for k≤h/2 use s≤k−1; for h/2<k≤h−2 use s≤2; for k=h−1 use s=1. At k=h or h+1 the first trial works (when k is odd), except h=3,k=3. The small h≤4 cases give the single exceptional normalized orbit {0,1,3} modulo 7 (the reflection-normalized k=5 is the same case).

## Why seven really differs

For a Fano triple modulo 7, the six nonzero ordered differences occur once each. Its seven translates are the lines of the Fano plane. In any two-coloring a line is monochromatic: if the smaller color has one or two points, some line misses it; if it has three points, they are either a line themselves or meet only six of the seven lines, leaving a line in the larger color. This still holds in each order-seven coset of a larger cycle. Reflection reversing signs *without* an independent flip is weaker: for the exceptional {0,1,3}, the positive set {0,2,3} has no positive translate of that triple, while its negative complement has no negative reflected translate, as a seven-shift check shows.

For the action with independent sign reversal, a universal triple exists exactly when 7 divides m. Four pins cannot work: every three-subset would have to be a Fano difference triple. A Fano triple fixes its containing order-seven coset, and any further pin outside that coset violates the three-subset criterion. Inside the coset normalize a triple to {0,1,3}; each fourth label 2,4,5,6 creates a three-subset with repeated unsigned separation, hence not a Fano difference triple. Mixed-sign pinned patterns never cover the uniformly signed word, and the two-pin parity criterion completes all smaller cases. Thus the isolated seven obstruction depends on the precise action of reflection and sign, not on a Fermat-prime family.

## Archive draws

- [Two-tower clock and shell CRT witnesses](https://github.com/eliottcassidy2000/math/commit/dba3832fdd0e5e610d2c07223fc33f53f4510ec3): retain enough CRT factors to separate all three labels without making the dilation invertible on the original cycle.
- [Ordered mex transport and odd-cycle obstruction](https://github.com/eliottcassidy2000/math/commit/18726d743a77201002681689d17bdd18a4642bc2): compare the binary odd-cycle witness with a genuine three-point obstruction.
- [Multiscale Lonely Runner witness](https://github.com/eliottcassidy2000/math/commit/90b87e55c59828a3cc8735fe110d2cca205377f2): distinguish a witness on a quotient from a stronger witness surviving every sign action.
