# Two improved distinct Pollock banks still benefit from interleaving

Use the exact sumset composition and replay in [the two-fiber method](https://github.com/eliottcassidy2000/math/blob/d012944b5149c8a3dc272349a80206e862c3d730/research/pollock-interleaved-two-fiber-ladders.md). This note applies it to two newer moment pairs, not the original radices 69.5 and 108. For the six-slot bank use [the new distinct fiber](https://github.com/eliottcassidy2000/math/blob/47bcc1f373ca9a29c34d0530f02ec234ffb44af4/research/heraclitus-pollock-six-distinct-slot-gap-bank-and-exact-radices.md); for the eight-slot bank use [the shifted-moment and octahedral-transfer result](https://github.com/eliottcassidy2000/math/blob/b87ab47cd7d60f2bf981c47ff8a560e7fa8b2df9/research/hardy-pollock-sparse-radix-628-and-octahedral-transfer.md).

| New fiber | Full output count | Separate stage factor | Fused scales | Endpoints of fused chain | Max gap | Fused factor |
|---|---:|---:|---:|---:|---:|---:|
| 6 distinct, (185,7759) | 864 | (775/4)² | 3, 8 | 31,565,913–35,292,653 | 78 | 1,863,409/39 |
| 8 distinct, (160,4704) | 2,266 | (1886/3)² | 4, 7 | 10,375,421–11,970,764 | 4 | 1,595,347/4 |

The two fused factors are approximately 47,779.72 and 398,836.75, respectively. Each is strictly higher than the square of its corresponding single-bank optimum. Neither row claims best possible scales. The complete eight-slot fiber (not just the cap-50 test) still has unique optimum gap 6 and width 3,766 in the evaluation, so that comparison is against the full bank. In the six-slot case the single-bank optimum has gap 32 and width 6,168. Shifting one scaled list above the other yields globally distinct indices without changing the displayed widths or gaps.

The 12-slot row gives 12 log_(1863409/39) M+O(1) distinct positive tetrahedral terms over a constructed interval of length at least M, at total centered-index cost O(M^(1/3)). Its coefficient of ln M is about 1.114, versus about 1.139 for the six-slot bank used on its own. This is a fixed-bank improvement, not an asymptotic record among constructions that change banks with M, or a fixed-slot solution. The octahedral transfer follows from the same fixed pair of moments and the [four-residue selector](https://github.com/eliottcassidy2000/math/blob/b87ab47cd7d60f2bf981c47ff8a560e7fa8b2df9/research/hardy-pollock-sparse-radix-628-and-octahedral-transfer.md#exact-octahedral-transfer-including-the-residue-gap), with one additional slot. A prescribed external CRT dilation common to both factors multiplies every fused gap by the same cube, so it does not change W/g; its absolute start threshold is still the maximum gap times that cube.

Replay with the functions `fiber`, `sum`, and `opt` from the linked method:
```js
for(const [k,S,Q,a,b] of [[6,185,7759,3,8],[8,160,4704,4,7]]){
  const {A,rows,nodes}=fiber(k,S,Q,1), B=sum(A,A,a,b);
  console.log(A.length,rows,nodes,opt(A),B.length,opt(B));
}
// 864 1139 571454 [6168,32,59347,65515] 601782 [3726740,78,31565913,35292653]
// 2266 6311 2391640 [3766,6,25493,29259] 1402227 [1595343,4,10375421,11970764]
```
