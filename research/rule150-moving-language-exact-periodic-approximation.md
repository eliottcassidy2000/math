# Exact periodic approximation of Rule 150's moving language

Let a finite Rule 150 seed have diameter D and observe the set of words of width k that appear anywhere on each row. Take B=2^b>D and B≥k. At each low residue r (0≤r<B) the entire language is the union, over low spatial offsets, of linear images of one high four-cell language, as in the [dyadic cutoff](https://github.com/eliottcassidy2000/math/blob/5031b0e6bcdb88b23b24230d441532bf58bb8739/research/rule90-arbitrary-window-pattern-universal-dyadic-cutoff.md). Use the [six high states](https://github.com/eliottcassidy2000/math/blob/2f993c017179383172b2ea77358bfde9f351e168/research/rule150-four-word-spatial-language-six-states.md) A–F. Let h count the low residues for which the images of D and F differ; equivalently compare the whole languages at 15B+r and 7B+r. This is the test from [Abel's periodicity criterion](https://github.com/eliottcassidy2000/abstract-structures/blob/b9915ab374707e1fed1703849aa6e3d815a6eb42/abstract-concepts/rule150-arbitrary-seed-moving-language-periodicity-test.md).

For **any period P=2^e q with q odd and e≥b+3**, the smallest possible density of mismatches between the moving language and an eventually P-periodic sequence of language sets is exactly
```
h / (3·2^e).
```
An arbitrary odd factor makes no improvement. This refines the yes/no result into an exact cost. For instance the Rule 150 singleton four-cell language itself has exact mismatch density 1/(3·2^e) for e≥3.

## Proof

Each period class fixes t mod 2^e, hence fixes r and the high time a mod 2^(e−b) for t=Ba+r. Except on the high class a≡−1 mod 2^(e−b), the high state is already constant: either a mod 8 decides it or the residue determines the entire valuation v₂(a+1). On the remaining class, write a+1=2^(e−b)u. Conditioned on any of the q odd residue classes of t, u varies through an odd-modulus arithmetic progression, so the exact 2-adic valuation j of u has limiting frequency 2^(−j−1). Its parity is even with probability 2/3 and odd with probability 1/3. The high state is D or F according to the parity of e−b+j. If these two high states yield one low image there is nothing to pay; if they yield different images, the best possible periodic value incurs conditional error 1/3. The high exceptional class has total time density 2^−e per fixed low residue. At most finitely many initial changes are immaterial. The singleton specialization uses the six-state table directly, treating the low block as trivial.

This concerns a moving spatial set, not a readout fixed at one lattice site. It gives a metric version of the same phase comparison; it does not transfer the additive approximation cost to Rule 30 without a bound on its later nonlinear sources.

## Smaller valid block size

[Paley's four-tile refinement](https://github.com/eliottcassidy2000/math/blob/0da173f518a04649b1aabeebe4d663220fa2b615/research/rule150-finite-seed-spatial-language-periodicity-dichotomy.md) allows the smaller dyadic B with 2B≥D+k. Indeed the union of contributing high shifts lies in an interval of diameter D+2b_low+k−1≤4B−3, where b_low<B is the low time. Thus at most four consecutive multiples of B contribute. The same density proof works with that B. It is enough to compare 3B+r and 7B+r for the two marked phases (15 has the same high state as 3).
