# Six-word Gilbreath sectors: the exact equality boundary

Use B binary columns and C ternary columns; six words can agree at most d times per pair. [The round-robin construction and its ternary buffer](https://github.com/eliottcassidy2000/math/blob/1d9c3c8550858762be2f7bb1682fa645f4ff9820/research/hadamard-gilbreath-six-word-ternary-buffer.md) explain the bound 2B+C ≤ 5d. On **equality** 2B+C=5d, with B+C>0, six words exist iff C is at least the table entry for B mod 10:
```
B mod 10:    0 1 2 3 4 5 6 7 8 9
minimum C:   0 3 6 4 2 5 3 6 4 7
```

**Necessity.** Every binary column must have a 3+3 split, every ternary column a 2+2+2 split, and every pair must agree exactly d times. The ternary agreement graph mod 2 is the XOR of C perfect matchings. For each pair its binary distance mod 2 is a cut given by the row parities. The exact total agreement count says the ternary agreement graph must therefore be that cut when B−d is even, or the complement of a cut when B−d is odd. The equality congruence fixes C mod 5; there are just four minimum congruent choices to exclude:
- B=2 mod 10, C=1: B−d is odd, but a perfect matching cannot be a complement of a cut (one side has at least three elements).
- B=5 mod 10, C=0: B−d is odd, but a cut cannot have all edges of K6.
- B=7 mod 10, C=1: B−d is even, but a nonempty cut has at least five edges, not three.
- B=9 mod 10, C=2: B−d is odd. The XOR of two perfect matchings has maximum degree two and is a union of even cycles. A complement of a cut with maximum degree two on six vertices consists of two triangles.

**Constructions.** Columns concatenate, adding the common pair agreement count. For (B,C)=(10,0) use all ten balanced splits; for (0,5) use a round-robin factorization of K6; for (1,3) use a balanced split and the three matchings of the complementary K3,3. Below are three more blocks. A binary triple names one half of the split, and each ternary token lists the three pairs carrying equal symbols. Count directly that all fifteen pairs agree exactly (2B+C)/5 times.
```
(B,C)    binary triples               ternary matchings
(3,4)    012 013 024                  03/14/25  04/15/23  05/12/34  05/14/23
(4,2)    012 013 024 034              05/14/23  05/14/23
(6,3)    012 013 023 014 024 034      05/12/34  05/13/24  05/14/23
```
Use twice (1,3) for residue 2, (4,2)+(1,3) for 5, (6,3)+(1,3) for 7, twice (4,2) for 8, and (6,3)+(3,4) for 9. Adding (10,0) and (0,5) fills every larger admissible boundary point. All constructed nonempty blocks have d<B+C, so their words are distinct. This classifies existence on the equality boundary, not all slack cases or all prefix tilings.
