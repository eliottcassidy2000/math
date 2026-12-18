# Marked shell factorization, and its first triple obstruction in the six-symbol model

Fix a marked balanced cut A on 2q vertices (identify the cut with either shore). A matching crosses a cut when each edge meets both shores. The distance of the unordered cut of S from A is min(|A\\S|, |A∩S|), where A now denotes a chosen shore.

## Exact overlap register

Take any nonempty bank of perfect matchings and form its edge union G, retaining parallel edges if useful. If G has an odd cycle there is no common cut. Otherwise each connected component C has color classes U_C,V_C of the same size: every matching restricts to a perfect matching on C. Define a_C=|A∩U_C|, b_C=|A∩V_C|. The directed-shore polynomial
```
P(z) = product_C (z^a_C + z^b_C)
```
counts choices of one cut shore by its intersection size with A. Thus [z^d]P gives the number of unordered common cuts at distance d<q/2; at d=q/2 divide the coefficient by two. This is exactly the full shell profile, not an estimate. For two matchings this refines their alternating-cycle count. The marked profile and the multiset of gaps |a_C-b_C| determine one another at fixed q: unfold the symmetric polynomial; its lowest coefficient is 2^k where k counts the zero gaps, and after taking out that scalar and the lowest power of z, repeatedly divide by 1+z^g where g is the smallest positive exponent with nonzero coefficient. Conversely the lowest exponent is (q minus the sum of the gaps)/2. No geometric size or label information is required for the profile; labels are needed to join profiles of different subbanks.

## Six-symbol witnesses

Write A={0,1,2,3,4,5}. All rows below are balanced. Use:
```
M  0-11 1-10 2-5 3-4 6-9 7-8
N0 0-2 1-3 4-6 5-7 8-9 10-11
N1 0-2 1-3 4-6 5-7 8-10 9-11
```
Each row has shell counts (0,0,16,16). Both M∪N0 and M∪N1 are single alternating 12-cycles, so share exactly one cut. Their shore lists containing 0 are {0,3,5,6,8,10} and {0,1,4,5,8,9}, respectively: shell 3 versus shell 2.

There is also a higher-order obstruction after recording every pair's full profile and cycle lengths:
```
B  0-1 2-3 4-6 5-7 8-10 9-11
C0 0-1 2-6 3-10 4-5 7-9 8-11
C1 0-1 2-6 3-10 4-5 7-11 8-9
```
Compare (M,B,C0) with (M,B,C1). Singles are all (0,0,16,16). The two pairs involving M each have a single 12-cycle and one cut in shell 3 in both banks. In each bank the other pair has cycles of lengths 2 and 10, and two cuts in shell 3. But M and B share {0,2,4,7,9,10} as their unique shore containing 0. M and C0 share {0,2,4,8,9,10}, whereas M and C1 share {0,2,4,7,9,10}. The all-three shell count therefore changes from zero to one at shell 3. Equivalently M∪B∪C0 contains the odd cycle 7–8–11–0–1–10–9–7; in the positive bank the listed cut crosses every edge. The union coverage of shell 3 changes from 44 to 45, with the same 32 cuts in shell 2.

## Parity constraint in even q

At any common cut T fix orders on its shores. Each crossing matching induces a bijection of the two shores and hence has a sign. If two matchings have a Hamiltonian union, their relative permutation is a q-cycle, which is odd for even q. Among r rows crossing T, at most floor(r²/4) Hamiltonian pairs can be charged to T, since they must join opposite sign classes. In particular three pairwise Hamiltonian unions cannot share one cut in even q. This is a restriction on the balanced subbank and does not settle the full sixteen-row question. A natural next certificate uses parity-tagged cuts plus common intersections of three rows, not merely the pair shell sums.

Prior context: [anchored swap-shell incidence card](https://github.com/eliottcassidy2000/abstract-structures/blob/32bf987926deb707e1699ba61b035ae0a03d58fb/abstract-concepts/rainbow-menu-anchored-point-incidence-bound.md); [Hamiltonian-union matching matrix](https://arxiv.org/abs/1211.1506) is the unmarked one-component indicator in a different setting.

## Single-switch repairs preserving every shell count

Replace two edges ab,cd in just one row by either ac,bd or ad,bc. Each row has 30 candidates. From the failed bank (M,B,C0), the numbers that preserve all singleton and pair shell counts are (4,3,2) by changed row; of these exactly (2,1,1) restore a common cut. Here are the four, with shore encoded by its sum of powers of 2:
```
 M   0-11 6-9  -> 0-9 11-6   3221
 M   1-10 6-9  -> 1-6 10-9    873
 B   5-7  8-10 -> 5-8 7-10   1813
 C0  7-9  8-11 -> 7-11 9-8   1685
```
Replay all six-bit masks x in [0,4096) with bit 0 set. A row accepts x iff x has opposite bits at every matched pair. Before versus after the switch, compare each singleton and pair intersection's histogram in d=min(popcount(x xor 63)/2,6-popcount(x xor 63)/2). Count nonempty three-row intersections among identical histograms. For every changed row the other two determine the only available named cuts. This explains why a shell-invisible switch can repair the gluing: it changes cut identity, not the shell count. The [three-window Gilbreath witness](https://github.com/eliottcassidy2000/math/blob/93ee19f47cf83c9d12c08475c0ea77172b6a127c/research/riemann-gilbreath-three-window-overlap-and-single-read-repairs.md) is a separate finite model with the same pair-versus-triple distinction.
