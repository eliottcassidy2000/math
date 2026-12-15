# A nine-bit affine raw-fault bank needs more than one transverse pair

Hardy's [489-read construction](https://github.com/eliottcassidy2000/math/blob/ed6e59a53185720274e3aa53f68b0e0b0f89460d/research/hardy_selfridge_fermat_raw_fault_nine_bit_solution_20261215.md) settles existence. Here is a restriction on other designs: with affine four-dimensional column sets, **at least two pairs of column directions must intersect trivially**. Even for nonlinear column sets, if five of the six pairs share a nonzero column period, the sixth pair must overlap in exactly 24 signatures, and the entire multiplicity census is forced.

Use the setup and [pairwise-period lemma](https://github.com/eliottcassidy2000/math/blob/bcc898d4b2b417821935bf88aba001b4e454f93a/research/selfridge_raw_fault_nine_bits_pairwise_period_barrier_20261215.md): each block labels its 144 edges distinctly, the 480 data labels are private, and the 96 forest incidences use U<=32 labels, of multiplicities i=1,2,3,4. Write n_i for their counts and T for the sum of six pair overlaps. Put z=32-U, t=T-96. Counting first and second incidence moments gives
```
n4 = 3z + 2n1 + n2
t  = 6z + 3n1 + n2
n2+n4 <= 2t.
```
Each pair with a shared period has overlap at most 16 and at most one overlapping edge per column in each endpoint block: translation pairs columns, and two rows in one column pair would put a rectangle in the forest.

Suppose the only potentially aperiodic pair is 12, with overlap L<=24, the forest size. The deficit of the five periodic pairs from 16 is D=80+L-T=L-16-t. In block 3, each column with all three periodic overlaps present has an odd incidence count (three), so contains an edge of even global multiplicity: a multiplicity-i label contributes i-1 incidences. There are at least 16 minus the sum of its three pair deficits such columns. The same holds in block 4. Summed, the two blocks contribute at least 32-2D even-multiplicity incidences, since the shared pair 34 is counted twice and the others once. Each even-multiplicity label can provide at most one in each of these two blocks, so
```
32-2D <= 2(n2+n4) <= 4t .
```
This gives t>=32-L. But D>=0 gives t<=L-16. Therefore L>=24. At L=24 equality forces t=8,D=0,z=n1=0,n2=n4=8,n3=16. Each double label lies in blocks 3 and 4 only, because every even label must contribute to both. Every column of blocks 3 and 4 has one even label. As a result the exceptional overlap 12 consists of eight quadruple plus sixteen triple labels.

If the column sets for 12 have complementary directions in an eight-dimensional hyperplane, let a,b be the numbers of the nine row cosets of each block in the same one of its two sectors. Two such cosets meet in one point exactly when they are in the same sector. So
```
L = ab + (9-a)(9-b) = (81+(2a-9)(2b-9))/2.
```
The only values <=24 are 0,9,16,18,23: the negative odd product must have magnitude at least 33, and 33 does not occur. In particular L=24 is impossible. If the directions have nonzero intersection they share a period; the same argument already excludes all six periodic. Hardy's successful construction has four transverse pairs. The cases of two or three remain outside this argument.

**Fan-in baseline.** In any nine-check construction restricted to forest-only pools, the forest labels are the literal membership words of the pools, so their Hamming weights summed with multiplicity equal total fan-in on those pools. A label occurs at most four times. The cheapest multiset of 96 words with this cap consists of four zero words, four copies of each of the nine unit words, and 56 words of weight two. This costs 148 incidences; some check therefore has fan-in at least 17. This is just a counting lower bound; it does not match Hardy's 24, and it does not lower-bound the fan-in of pools mixing data and forest cells under an arbitrary implementation of the same effective signatures.
