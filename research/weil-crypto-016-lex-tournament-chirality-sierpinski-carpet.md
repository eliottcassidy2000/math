# A literal self-affine Sierpiński carpet from the four tournament types

Session 120/223, [pinned 000016 overview](https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000016-fast-hash-to-group-p384-p521/README.md). Abstract mapping/composition motif only; independent tournament/metric/fractal mathematics, no hash-to-group algorithm or security analysis.

Prior work determined the exact triangle/chirality convex hull in arbitrary size. Here recursively compose the four isomorphism classes of size four. Their pair of exact invariants (directed triangle count t, first converse-odd tetrahedral statistic C) is
 (0,0), (1,1), (1,-1), (2,0).
These four local marked states generate a genuine anisotropic carpet when iterated; no analogy without an equation.

## Exact weighted lexicographic composition
Let H be an outer tournament whose vertex i is replaced by a tournament T_i of size n_i. Every cross-block edge follows H. Set s_i=(sum_{i→j} n_j - sum_{j→i} n_j)/2; this is the centered weighted outer degree. Then
 
 t(H[T_i]) = sum_i t(T_i) + sum_(outer directed triangle i,j,k) n_i n_j n_k,
 C(H[T_i]) = sum_i C(T_i) + sum_i s_i Q_i + (1/3) sum_i n_i s_i³,
 Q_i=sum_(v in block i)(d_v-(n_i-1)/2)².
 
The first equality follows by separating cyclic triples entirely inside a block from triples with three distinct blocks (two in one block cannot be cyclic). For the second, each vertex's centered total score is its own inner centered score plus s_i. Expand its cube; linear centered sums vanish. Use C=(1/3)sum centered scores³. In particular Q_i=n_i(n_i²-1)/12-2t(T_i). This is an exact nonuniform weight law including the coupling that is lost if only block sizes are kept.

For equal inner identical tournament U on n vertices and outer H on m, Q_i is constant and sum s_i=0:
 t(H[U]) = m t(U)+n³ t(H),
 C(H[U]) = m C(U)+n⁴ C(H).
An adjacent two-factor order switch therefore compares t(H)/(m³-m) vs t(U)/(n³-n) for triangle count; for C use exponent4 instead. Earlier/later factors cannot change the sign of a swap for either individual statistic: prefix multiplication and suffix size powers are positive. Thus each statistic is separately maximized by sorting factors in descending normalized ratio, but the orderings can conflict. A high-cycle regular tournament and low-cycle chiral tournament are a direct conflict, so composition is not an unordered multiset operation.

## Four-digit recursive carpet and exact decoder
For a word T_1,...,T_r of size-four tournament types and outer-to-inner lex product, put
 X_r=64 t(product)/(4^r)^3, Y_r=256 C(product)/(4^r)^4.
The identities above give
 X_r=sum_{j=1}^r t(T_j) 16^(-(j-1)),
 Y_r=sum_{j=1}^r C(T_j) 64^(-(j-1)).
Both digit expansions uniquely determine their respective digit words: at the first differing digit, the remaining geometric tail is smaller than the unit separation (even for signed C). The pair determines the original four-type word. Thus exactly 4^r distinct joint marked outcomes, 3^r distinct first coordinates and 3^r distinct second coordinates. A given X-word with k occurrences of digit1 has exactly 2^k possible Y outcomes (the chirality signs). This is a real recursive 3/4 split. It does not count all tournaments on 4^r vertices, nor assert a unique factorization for arbitrary lex products.

After scaling x=X/16 and y=(Y+64/63)/64, the infinite word set is precisely the Bedford–McMullen carpet with horizontal base16 and vertical base64 and digit positions (0,1),(1,0),(1,2),(2,1). The centered vertical digit +1 shift converts the signed digits to nonnegative ones. All four rectangles are disjoint except for irrelevant ambient boundaries; separated coordinates also give direct coding uniqueness. The primary carpet dimension theorem is [McMullen, The Hausdorff dimension of general Sierpiński carpets (1984)](https://abel.math.harvard.edu/~ctm/papers/home/text/papers/carpets/carpets.pdf). Its column counts here are 1,2,1, giving

 Hausdorff dimension = log(2+2^(2/3))/log 16 = 0.4607347599... .
 Box dimension = [2 log 4+log 3]/[6 log 4] = 0.4654135417... .

Direct box proof: at common resolution 4^(-6l), retain first 3l horizontal choices, first 2l vertical choices. There are 4^(2l) jointly chosen prefixes, then 3^l additional horizontal possibilities. Strong digit separation gives comparable disjoint approximate squares at that scale, and extension tails fit a bounded number of such squares per prefix. Taking the ratio of logs yields the formula (intermediate scales differ by bounded factor). Hausdorff formula applies exactly to this rectangular IFS and hence differs strictly from box dimension (column counts not equal).

Get the limiting feasible hull of arbitrary tournaments from previous result, but this recursive subfamily is a proper zero-area fractal subset of its marked-statistic plane. At base3 all local C=0 so only the one-dimensional triangle-coordinate Cantor set survives; at base4 the first converse-odd coordinate genuinely turns on.

Exact finite verification: all sixteen ordered products of the four size-four types and all sixty-four ordered triples, physical outdegrees and triangle counts against formulas, all pass. No integer-rounding assumption.

## Archive roots
- [March fractal tournament codec](https://github.com/eliottcassidy2000/math/blob/main/07-reflections/fractal-tournament-codec.md): deleting a fixed vertex loses no information about its residual; here actual Fractal dimension comes from a restricted marked product family, not all tournament types.
- [named-base triangle factors](https://github.com/eliottcassidy2000/math/blob/main/research/hadamard-tournament-sharp-named-base-triangle-factor-20261223.md): lexicographic triangle inflation supplies a genuine automorphism geometry, distinct from the newly activated chirality digit of four-point factors.
- [joint triangle/chirality hull](https://github.com/eliottcassidy2000/math/blob/main/research/weil-crypto-015-tournament-cycle-chirality-convex-hull.md): continuous feasible envelope versus exact discrete self-affine support.
- The peer field/lex Smith profiles likewise retain an ordered block word; this is an unweighted two-statistic decoder, not a Smith equivalence or an ordinary Aut tower.

No cryptographic claim, A000568 formula or global Chan–Pak result.
