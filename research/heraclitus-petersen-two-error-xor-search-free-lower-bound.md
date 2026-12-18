# No search is needed for the two-error Petersen XOR lower bound

[Euler's difference-mask proof](https://github.com/eliottcassidy2000/math/blob/bbd1cada265d3802d3a70255f991534155f0e635/research/project-zeros-petersen-two-error-xor-check-minima.md) identifies both models with systematic dimension-five linear codes of distance at least five. When the balance bit is present the systematic part is the even subspace of length six; when it is missing the systematic part is the whole five-cube. The one difference absent in each model already has weight at least five. A six-check full extension or a seven-check punctured extension would therefore give a binary linear [12,5,≥5] code. Here is a direct nonexistence proof for that code, replacing the exhaustive lower bound in both cases. The bound is consistent with the [primary tabulation by Grassl](https://www.codetables.de/BKLC/BKLC.php?k=5&n=13&q=2), which records the [12,5] upper bound inherited from Brouwer.

## Extend by parity

Append total parity to get an even binary linear code C of length 13, dimension 5, and minimum weight at least 6. Its minimum is exactly 6: each nonzero coordinate contributes 16 to the sum of weights of the 32 words, so all 31 nonzero words cannot weigh at least 8.

There are no identically zero coordinates. Indeed, choose a word u of weight 6 and delete its support. The projection has kernel precisely {0,u}: for any other word supported there, that word and its sum with u have complementary weights on the support, with one smaller than 6. On every nonzero projected word, the two lifts differing by u have at least one lift with weight at most 3 on u's support, so its projected weight is at least 3. The residual is therefore a dimension-four distance-three code on seven coordinates. If there had been an identically zero coordinate, it survives the deletion and the residual fits in length six. Its sixteen disjoint radius-one balls would require 16·7 slots in a cube of size 64, impossible.

## Count pairs of ones

Let a,b,c,d be the numbers of words of weights 6,8,10,12. Since all 13 coordinates are active, a+b+c+d=31 and 6a+8b+10c+12d=208. Thus b=11−2c−3d and a=20+c+2d. Let P count pairs of equal columns in a generator matrix for C. Each distinct pair of nonzero binary linear forms is jointly one on eight inputs; a repeated pair is jointly one on sixteen. Consequently
```
624 + 8P = 15a + 28b + 45c + 66d = 608 + 4c + 12d,
P = −2 + c/2 + 3d/2.
```
A distance-six code has at most one weight-12 word, since two such words differ in at most two coordinates. If d=1, then c=0, since a weight-10 word is at distance at most four from a weight-12 word. That makes P negative. Therefore d=0. The nonnegative integral P then forces c even and c≥4, while b≥0 gives c≤5. So c=4.

## The four words force the forbidden fifth weight

The four weight-10 words have zero sets of size three. They must be pairwise disjoint, since the distance of two such words is the size of the symmetric difference of their zero sets and must be at least six. Their zero sets cover twelve coordinates. The sum of the four words has a one on all those twelve coordinates (three of the four summands contribute there) and zero on the remaining coordinate. It is a weight-12 word, contradicting d=0.

Thus neither twelve-coordinate layout can correct two errors by linear checks. Euler's explicit thirteen-coordinate witnesses give sharpness: seven extra XOR checks with balance and eight without. This argument is about binary linear extension and does not preclude the shorter nonlinear layouts.
