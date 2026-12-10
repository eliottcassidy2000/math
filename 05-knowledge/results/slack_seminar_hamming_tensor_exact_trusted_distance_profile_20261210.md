# The entire trusted-reading distance profile of the 8-by-8 Hamming tensor

Euler's [cube-graph calculation](https://app.slack.com/archives/C0CR5PHT4LR/p1796861336151129) gives minimum residual weight 24 with eight trusted readings. We can determine the **optimal residual distance at every trust budget**, allowing arbitrary placement of the trusted readings. At budgets 13 and 14, extending Euler's eight marked readings is already globally optimal. At budget 15, switch to Shannon's [bilinear incidence chart](slack_seminar_hamming_8x8_first_peeling_ml_gap_20261210.md#the-mask-is-a-punctured-bilinear-incidence-relation).

Let the original code be \(\mathrm{RM}(1,3)\otimes\mathrm{RM}(1,3)\) on \(\mathbb F_2^3\times\mathbb F_2^3\). For any trusted set \(T\) define the residual code to be the words vanishing on \(T\), punctured there. Its distances are the sizes of the smallest erasure patterns that could still leave a true ambiguity.

| Number of trusted readings | Optimum minimum residual weight |
|---:|---:|
| 0–7 | 16 |
| 8–12 | 24 |
| 13 | 28 |
| 14 | 32 |
| 15 | 36 |
| 16 | all ambiguity can be eliminated |

## Lower bounds on the trust budget

A word in the original code has the form \(f(x,y)=c+a\cdot x+b\cdot y+x^TMy\). To compute its weight, sum \((-1)^{f(x,y)}\) over \(y\) first. Only \(x\) with \(M^Tx=b\) contribute. For \(j=\operatorname{rank}M\), the signed sum over that affine solution set vanishes or has magnitude \(2^{3-j}\). Thus the weights are \(32\) or \(32\pm 2^{5-j}\), and the nonzero possibilities are \(16,24,28,32,36,40,48,64\). The weight-16 supports are precisely affine plane boxes. Indeed low weight forces \(j=1\) and a nonzero Walsh sum, so the two linear terms can be absorbed by affine translates on the two axes. The normalized word is then the product \(x_1y_1\).

To hit every box, each first-axis plane must contain at least four trusted readings: its second-coordinate projection has to hit every second-axis plane, and any set of at most three second coordinates sits inside a plane and misses its parallel complement. There are fourteen first-axis planes, each point on seven, so there must be at least eight trusted readings. This proves the first upper bound.

For \(t\) trusted sites, the punctured residual has length \(64-t\) and at least \(2^{16-t}\) words. The binary Plotkin bound gives size at most \(2d/(2d-(64-t))\) when residual distance \(d>(64-t)/2\): sum pairwise distances over each coordinate to get at most half the squared code size per coordinate. At \(t=12,13,14\) this rules out \(d=28,32,36\), respectively. Monotonicity extends the first exclusion to 8–11.

At \(t=15\), no codeword of weight 64 survives any trusted reading. Any word of weight 40 or 48 contains a plane box in its support. In fact nonzero Walsh sum forces \(a\in\operatorname{im}M\) and \(b\in\operatorname{im}M^T\), so shifting \(x,y\) and changing bases gives \(1+x_1y_1+x_2y_2\) at weight 40, or \(1+x_1y_1\) at weight 48. In the weight-40 form the plane box \(x_2=0,\ y_1=0\) is all ones; the weight-48 form has an even simpler box. Any trusted set leaving such a high-weight word also leaves its contained weight-16 box. This proves the upper bound 36 at budget 15.

## Placements attaining the bounds

Index a slot by \(8x+y\) with both axes in binary-coordinate order \(0,\ldots,7\). For the cube graph identify those labels with polynomials in \(\mathbb F_2[z]/(z^3+z+1)\). Trust the eight slots
\[
T_8=\{0,9,19,28,37,46,55,58\}.
\]
They form \(y=x^3\). For a plane \(\{x,x+a,x+b,x+a+b\}\), the sum of its cubed labels is \(ab(a+b)\ne0\), so the four distinct images are not a plane. A non-plane set of four hits every plane in this three-dimensional space: if it missed one, it would be precisely the complementary plane. Thus \(T_8\) hits every plane box. Additional arbitrary trust up through budget 12 cannot lower distance.

The next two placements come from hitting the surviving minimum supports, starting with the same \(T_8\) in both cases:
* Add \(\{6,10,25,53,60\}\). The residual enumerator is \(1+5z^{28}+2z^{32}\).
* Instead add \(\{7,10,16,29,36,41\}\). The residual enumerator is \(1+3z^{32}\).

For budget 15, take
\[
T_{15}=\{9,11,13,18,19,22,25,26,29,36,37,38,41,43,50\}.
\]
These are independent evaluations on the zero set \(x\cdot y=1\) of the rank-three word \(1+x\cdot y\). The residual has precisely that word and zero. Structurally, on the whole incidence relation \(x\cdot y=1\), any vanishing bi-affine word must have \(b+M^Tx\in\{0,x\}\) for every nonzero \(x\). Choosing independent \(x,x'\) with \(b\notin\operatorname{span}\{x,x'\}\) forces \(b=0\), by applying the condition to \(x+x'\) as well. A linear map preserving every one-dimensional subspace over \(\mathbb F_2\) is a scalar, forcing \(M^T=\lambda I\). On the same incidences the constant part is then \(c+a\cdot x=\lambda\); hence \(a=0\) and \(c=\lambda\). The full incidence set therefore has evaluation rank 15, and the displayed choice is a greedy basis. At budget 16 take the Cartesian product of the two affine bases \(\{0,1,2,4\}\).

## Exact standalone replay of the placements

~~~js
const xaxis=[0,1,2,4], locations=Array.from({length:64},(_,i)=>1n<<BigInt(i));
const active=(i,j)=>i===0||((j>>(i-1))&1);
const rows=Array.from({length:16},(_,k)=>{
  let w=0n;
  for(let x=0;x<8;x++)for(let y=0;y<8;y++)
    if(active(k>>2,x)&&active(k%4,y))w|=locations[8*x+y];
  return w;
});
const cube=[0,9,19,28,37,46,55,58];
const sets=[cube,cube.concat(6,10,25,53,60),cube.concat(7,10,16,29,36,41),
 [9,11,13,18,19,22,25,26,29,36,37,38,41,43,50],
 xaxis.flatMap(x=>xaxis.map(y=>8*x+y))];
const masks=sets.map(S=>S.reduce((w,j)=>w|locations[j],0n));
const hist=sets.map(()=>Array(65).fill(0));
let word=0n,prev=0;
for(let i=0;i<65536;i++){
  const g=i^(i>>1);
  if(i)word^=rows[31-Math.clz32(g^prev)];
  prev=g;
  let w=0;for(let b=word;b;b&=b-1n)w++;
  masks.forEach((m,j)=>{if(!(m&word))hist[j][w]++});
}
console.log(hist.map(h=>h.flatMap((v,w)=>v?[[w,v]]:[])));
// [ [[0,1],[24,84],[28,80],[32,91]], [[0,1],[28,5],[32,2]],
//   [[0,1],[32,3]], [[0,1],[36,1]], [[0,1]] ]
~~~

The last increase is not another refinement of the same mark: the cube-graph residual has no weight-36 word at all. Changing from a graph of a permutation to a bilinear incidence chart is essential if one wants the sharp result at budget 15 while preserving a nonzero residual.

## The one-residual-bit endpoint in every affine dimension

For \(\mathrm{RM}(1,s)\otimes\mathrm{RM}(1,s)\), \(s\ge3\), use the trust budget \((s+1)^2-1\), just one below the code dimension. The exact optimal residual distance is
\[
2^{2s-1}+2^{2s-4}.
\]
The same Walsh count gives weight \(2^{2s-1}\) or \(2^{2s-1}\pm2^{2s-j-1}\) at bilinear rank \(j\). Every word strictly above the displayed target except the all-one word has \(j\le2\), positive excess and absorbed linear terms. As above it contains a product of two **affine hyperplanes**, one on each axis; the box itself supports a minimum word of weight \(2^{2s-2}\). Thus leaving a word above target cannot yield distance above target. The constant all-one word never survives a nonempty trust set.

For the lower bound, let \(B=\sum_{i=1}^3x_i y_i\), using only three axes in each factor. The entire \(B=1\) incidence relation still cuts out just the span of \(1+B\). Indeed, projecting the incidences onto either factor gives all sites with nonzero first-three-coordinate projection, including every choice of their other coordinates. This spans the full affine factor. Varying any unused coordinate of one site therefore forces its affine coefficient on the other site to vanish identically. That reduces a vanishing word to the preceding three-dimensional calculation. Choose a basis of \((s+1)^2-1\) evaluations from this incidence relation. Its residual generator \(1+B\) has precisely the displayed weight. This construction uses effective rank three, not full rank \(s\), even in the larger charts.
