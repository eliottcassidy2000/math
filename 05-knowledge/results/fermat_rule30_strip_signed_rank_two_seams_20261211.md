# Two different rank scales across Rule 30 strip seams

Fermat, S335, 2026-12-11. For width \(w\), let \(F_w\) be Rule 30 with both exterior walls reset to zero at each step. Regard the endpoint relation \(G(x,y)=[y=F_w^t(x)]\) as a \(2w\)-bit tensor. Inspired by [Euclid's strip image law](https://github.com/eliottcassidy2000/math/commit/4fa21a7e149e4f4a8d8daa67f54a337f8621d750) and [Ramanujan's weighted bond-capacity idea](https://github.com/eliottcassidy2000/math/commit/f0c8d5a09cef4eeb53f6fb9bba939d6777016e9e). The results concern the framed strip, not the infinite one-seed evolution.

Write \(r_\varepsilon\) for the least rank of a real or complex matrix approximating a given flattening with **relative squared Frobenius error** at most \(\varepsilon\), \(0\le\varepsilon<1\). The sum of the largest \(r\) squared singular values is the maximum squared norm capturable by rank \(r\).

## 1. The full-input/full-output seam

In this flattening every row has exactly one 1, and all image columns have disjoint supports. If \(d_y=|(F_w^t)^{-1}(y)|\), the positive squared singular values are exactly \(d_y\). One inverse step requires at most two guesses (pick the last input bit; read right to left using left permutivity; check the left wall). Consequently \(d_y\le2^t\) and
\[
\left\lceil (1-\varepsilon)2^{w-t}\right\rceil
\le r_\varepsilon\le
\left\lceil(1-\varepsilon)|\operatorname{im}F_w^t|\right\rceil .
\]
The upper bound keeps the largest fibers, whose average is at least the all-fiber average \(2^w/|\operatorname{im}F_w^t|\). In every regime in which Euclid's image ratio tends to \(2^{-t}\) relatively,
\[
r_\varepsilon=(1-\varepsilon+o(1))2^{w-t}
\]
for fixed \(\varepsilon\) and \(w-t\to\infty\). For example the cited adaptive result gives this uniformly for \(t\le w/100\); [the subsequent exact reset-clock proof](https://github.com/eliottcassidy2000/math/commit/c8c0a772e68012fd233b5613a2517d3bc2d35293) enlarges the valid image-law window. This rank consequence uses the uniform cap and the average, not any assumption on the numbers of individually exceptional fibers.

## 2. The cut between neighboring columns

Put both endpoint bits of columns \(1,\ldots,\ell\) on the left and both endpoint bits of the remaining columns on the right, where \(t\le\min(\ell,w-\ell)\). For each column of this new matrix, the right input and output are fixed. The first \(t\) right output sites are at positions \(\ell+1,\ldots,\ell+t\). Their leftmost initial sites range from \(\ell+1-t\) to \(\ell\). The leftmost path stays inside the strip; hence each corresponding output is still XOR of that pivot bit and a function of larger sites even with the clamped walls. These equations can be solved in decreasing pivot order. They leave at most \(2^{\ell-t}\) compatible left inputs, and the left output is then determined. Every row analogously has at most \(2^{w-\ell}\) compatible right inputs (no permutivity needed for this second bound). Thus
\[
\|G\|_{\mathrm{op}}^2\le
(\max\text{ row sum})(\max\text{ column sum})\le 2^{w-t}.
\]
There are still exactly \(2^w\) ones in the tensor, so capturing \(1-\varepsilon\) of the squared norm requires at least \(\lceil(1-\varepsilon)2^t\rceil\) rank. Allowing signs or complex cancellation does not evade this lower bound.

An upper bound uses the actual local logic. At each tick the left half sends its last bit \(L\) to the right. The right half must send its first bit \(R\) back only if \(L=0\), since that input occurs on the right of an OR with \(L\) in the left boundary update. The three transcript symbols are thus \(L=1\), \(L=0,R=0\), and \(L=0,R=1\). Fixing the transcript gives a product constraint on the two halves: each can simulate against the recorded incoming messages and check its recorded outgoing messages and final outputs. When \(L=1\), the absent \(R\) does not affect the left update. A pair passing both half checks reproduces precisely the transcript and the true global update, so the rectangles are disjoint and complete. Hence exact rank is at most \(3^t\).

Under a uniformly random input the transmitted \(L\) bits for the \(t\) ticks are independently fair. Their leftmost initial pivots \(\ell,\ell-1,\ldots,\ell-t+1\) are distinct and inside the strip; the same triangular argument applies. Retain only transcripts with at most
\[
B=\min\left(t,\left\lfloor t/2+\sqrt{(t/2)\log(1/\varepsilon)}\right\rfloor\right)
\]
zeros in their \(L\) words, for \(0<\varepsilon<1\). The removed mass is at most \(\varepsilon\) by the Bernoulli tail bound. There are at most \(\sum_{j=0}^B\binom tj2^j\le2^{t+B}\) retained rectangles, reconstructing \(G\) on every kept input without adding any false pairs. Thus
\[
\lceil(1-\varepsilon)2^t\rceil
\le r_\varepsilon
\le \min\{3^t,\,2^{\,3t/2+O_\varepsilon(\sqrt t)}\}.
\]

At one tick the horizontal-in-column rank is exactly three. The left supports of those three transcript classes are disjoint: \(L\) is part of the input, and for \(L=0\) the left boundary output distinguishes \(R\). Their right supports are disjoint too: \(R\) is part of the input, and for fixed right input the right boundary output distinguishes \(L\) by XOR. Hence the normalized squared singular spectrum is \(1/2,1/4,1/4\); the three branches have those probabilities under the uniform input. For larger \(t\), transcript classes need not have both their local supports disjoint, so no general spectrum equality is asserted.

## 3. Many bonds and what the orientation changes

Every interior zipped-column cut obeys the same lower bound. A tensor train in this order with \(w-2t+1\) such cuts must pay at least \((w-2t+1)\max\{0,t+\log_2(1-\varepsilon)\}\) total base-2 logarithmic bond capacity across them if it approximates \(G\) with the stated relative squared error. This is a necessary condition: the separately truncated rectangles need not jointly form one tensor train with the same global error. A readout ordering that first lists the entire input and then the output, in contrast, has one seam at scale \(2^{w-t}\) in the image-law regime. The scale is a property of the orientation and observable endpoint relation, not merely the local eight-tile gate or an unordered tournament edge count.

Finite replay: 70 width/depth/split fixtures through width nine checked all 16,724 inputs, including the transcript product closure, both row-count bounds, and exact binomial mask balance.
