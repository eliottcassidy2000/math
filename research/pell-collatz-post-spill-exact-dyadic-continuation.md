# The Pell chord address realizes every admissible finite Collatz continuation

Continue [Neményi's exact Pell prefix](collatz-pell-chord-exact-halving-prefix-and-square-drops.md). Let R_n+S_n√2=(3+2√2)^n, t=1+v₂(n), and n=2^(t−1)j with j odd. Write m(j)=S_n/2^t. In the positive accelerated odd Collatz map, the seed R_(2n) has t steps of halving exponent 2. The following spill exponent is 3 for t odd, 4 for t even. Its **landing value** is
```
Y = (3^(t+1)m(j)²+1)/2     (t odd),
Y = (3^(t+1)m(j)²+1)/4     (t even).
```

**Continuation law.** For a specified nonempty finite word of positive exponents (e₁,…,e_h) after that landing, let E=Σe_i. If t is even, exactly four odd j classes modulo 2^(E+3) realize the word. If t is odd, words with e₁=1 never occur; every other word is realized by exactly four odd j classes modulo 2^(E+2). In relative density within fixed t, the two cases give 2^(−E), or 2^(1−E) for the admissible odd-t word. In particular once the first post-spill exponent is read, all later finite exponents have the usual independent geometric densities. These are densities of integer addresses j and existence of arbitrarily long finite continuations, not a claim that a fixed orbit obeys a random law.

## Proof: Pell index is a dyadic address

For two indices r,s of the same parity, hyperbolic addition in the Pell unit gives
```
S_r−S_s = 2 R_((r+s)/2) S_((r−s)/2).
```
The identity uses S_(-i)=−S_i. All R are odd and v₂(S_i)=1+v₂(i) for i≠0. Thus v₂(S_r−S_s)=1+v₂(r−s); for opposite parity indices this follows separately because one S_i has valuation one and the other valuation at least two. For fixed t it gives v₂(m(j)−m(j′))=v₂(j−j′), exactly. Hence j↦m(j) bijects the odd classes at **every** binary precision. This avoids an equidistribution assumption about Pell values of large real height.

Odd squares modulo 2^N, N≥3, are exactly the residues 1 mod 8, with precisely four roots per such residue. With t even the landing sends those square coordinates uniformly onto every odd Y; with t odd it sends them onto Y≡1 mod 4. Each finite accelerated exponent word of total E is precisely one odd Y class mod 2^(E+1): invert each map Y_old=(2^e Y_new−1)/3 in succession, requiring only that the terminal value be odd. First exponent 1 means Y≡3 mod 4, giving the only forbidden class when t is odd. Solving the landing equation for m² at precision 2^(E+3) or 2^(E+2), respectively, gives the four odd j classes stated. For construction, lift the square root in binary and invert the Pell isometry one bit at a time; choose any positive representative of the resulting index class.

## Mixture of chord rungs and the 144 example

Across all positive n, the density of t even is 1/3 and t odd is 2/3. Thus a post-spill word with e₁=1 has density (1/3)·2^(−E); a word with e₁≥2 has density (5/3)·2^(−E). Only the first post-spill exponent is biased; all later finite exponent densities factor in the same geometric way. At n=2 the marked 144 prefix lands at 61 and continues
```
61 → 23 → 35 → 53 → 5,  exponents (3,1,1,5).
```
This word has E=10 and density 1/1024 among rungs t=2. The associated 1440 scaling in earlier work does not select a continuation; the dyadic address does.

Archive parallels: the [marked Zeckendorf norm cube](https://github.com/eliottcassidy2000/math/commit/9c60df9578d1259b6a6baa1a578891c0e9a8c9be) retains a branch across reduction; the [Berggren shell mask](https://github.com/eliottcassidy2000/math/commit/54401d75680aa1511097dbbdb94cacf301ab98fd) distinguishes symbolic addresses from geometric shells; the [Witt-clock rewards](https://github.com/eliottcassidy2000/math/commit/b6d9eadf127eaf369ce96b8ab8d39844fea6994f) track precisely which new digit first changes a report. In this result the geometric Pell prefix restricts only the first admissible continuation cylinder, not all future words.
