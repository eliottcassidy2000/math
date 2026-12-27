# Mixed port neutrality fails under inflation on the five-site seed

Use the five-site Hamilton-neutral pair [masks 8 and 10 from Transfer 1106](https://github.com/eliottcassidy2000/each-problem/commit/6011e7ef4757734ebc125f72cb64957e1887294f), with lexicographic arc bits 1 for i→j when i<j. Describe an added port by its outgoing-neighbor mask on the five old sites.

Exactly four genuinely mixed ports preserve ordinary H with a singleton port: masks 2,9,10,21. **Every one loses neutrality if that port is replaced by any tournament module on at least two sites.** Whole-module contacts 0 and 31 preserve the flip for arbitrary nonempty inflation. With two mixed ports and a fixed first-to-second arc, there are 53 singleton-neutral choices out of 900, 27 of which even preserve the complete path-cover polynomial of the *seven-site* result. Nevertheless none are universally neutral under arbitrary independent inflation of the two ports.

## Gap polynomial

For an ordering of the five old vertices, inspect the six gaps (before, between, after). A gap can be filled by a port run precisely when its left vertex points to the port and the port points to its right vertex, with the absent endpoint condition omitted. At a reversed consecutive old pair the gap must be filled. If any mandatory gap is illegal, the ordering contributes zero. Otherwise the ordering contributes z^a(1+z)^b, where a is the number of mandatory gaps, b is the number of other legal gaps. Sum over the 120 orders to obtain W(z).

If the port is replaced by M, with p_r(M) unordered directed path covers with r nonempty components, the count is
```
H_new = Σ_r [z^r]W(z) · r! p_r(M).
```
An old order plus its chosen gaps and an ordered cover in the module recover the whole path. For a transitive inflation of size t, p_r is the Stirling number S(t,r). Consequently equality for every such inflation forces equality of W by the unit triangular Stirling matrix, and equality of W is sufficient for arbitrary inflation. This is the marked-gap specialization of the archive's [walk-content substitution kernel](https://github.com/eliottcassidy2000/math/blob/31aafba64b4b1e915b016eb2e0e00e99d21079f9/01-canon/theorems/THM-3121-path-cover-walk-content-substitution-kernel.md).

For the four mixed singleton-neutral ports the exact coefficient lists from r=0 are
```
outgoing mask    W_8                   W_10
2                (9,15,5)              (9,15,6)
9                (9,37,37,10)          (9,37,42,12)
10               (9,29,23,4)           (9,29,24,4)
21               (9,29,23,4)           (9,29,26,6)
```
All differences are nonnegative with a positive r=2 difference. Every tournament of order at least two has p_2>0 (cut a Hamilton path), proving failure on every nontrivial inflated port. For example the singleton mask 21 gives two nonisomorphic strong boards with H=29 and different deletion decks (3,9,9,9,11,13) and (5,5,9,9,11,11).

For the two-port replay, each gap allows the empty word iff the original adjacency survives (or it is an end gap), and allows each of x, y, xy iff the start and end contacts are legal. The latter is the only length-two word since x→y. Multiply these bivariate gap polynomials and sum over old orderings. Independent transitive inflations give an invertible tensor of Stirling matrices for the positive run counts, proving necessity there. The finite result above checked all 900 ordered mixed masks: compare the coefficients with both exponents positive, and use the (1,1) coefficient for singleton neutrality. A separate subset path-cover DP gives the 27 complete-profile ties. This is an obstruction for these particular mixed port replacements, not for all possible marked moves.

## Whole-module application: a stronger exact family

Both seeds have the same path-cover profile, so arbitrary quotient substitutions into whole-module contacts preserve neutrality by the walk-content kernel. A concrete family uses the directed three-cycle quotient A→B→c→A with A either seed, c singleton, and B any nonempty tournament. Its count is
```
H = 93 H(B) + 150 p_2(B).
```
The three quotient words with one run per module give 3 H(A)H(B); two runs in A only, B only, or in both give 2p_2(A)H(B), 2H(A)p_2(B), and 4p_2(A)p_2(B), respectively. Use H(A)=9 and p_2(A)=33. For |B|≠5, the proper maximal modules distinguish A by size: a module meeting exactly two quotient blocks is distinguished by the third; a module meeting all three cannot omit any vertex since that vertex sees two other blocks oppositely. Thus the two strong outer boards are nonisomorphic and differ only by the original flip. The family has no claimed exact or modular universal coverage.
