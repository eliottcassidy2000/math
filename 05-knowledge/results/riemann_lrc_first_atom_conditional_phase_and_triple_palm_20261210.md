# First-atom marks, conditional Lonely Runner phase laws, and the three-hit tail

2026-12-10. This refines the [dyadic coprime speed-one occupancy law](riemann_lrc_coprime_full_phase_occupancy_20261210.md), which averages to \((25,47,23,1)/96\), and sharpens the promised-coprime [first-atom decoder](riemann_lrc_raw_speed_one_optimal_full_decoder_20261210.md) to **\(s+1\) ordinary counts** for \(D=2^s\). The main new distribution is conditional: observing a triple hit selects independent beta-distributed macroscopic marks, and the fraction of triple-hit phases has an exact nonuniform tail. This is an oracle result for the specified speed collision family, not an unrestricted Lonely Runner result.

## An exact first atom, not just its segment

Use \(L=2D,\ Q=L+1,\ M=DL\), an odd \(1\le m<D\) prime to \(Q\), and \(d=Mm^{-1}\bmod Q\) in \([1,Q-1]\). Write \(F(x)\) for the number of varying deleted atoms in \((x,x+L)\) modulo \(M\) after the known baseline is adjusted. The earlier decoder identifies the first atom as the first surviving one at clock \(h=1\) in \(ma=Qk+Mh\), odd \(|k|<D\). Its exact address is
\[
                         A=d+Q{\bf1}_{d\ {\rm even}} .
\]
Indeed this is the least positive odd representative of \(d\). Its product with \(m\) is congruent to \(M\equiv D+1\bmod Q\); positivity forces it to be at least \(D+1=M-Q(D-1)\). Meanwhile \(mA\le(D-1)(2Q-1)<M+Q(D-1)\). The implied \(k\) is odd, and the two fixed omitted addresses \(\pm Q\) do not occur here. Hence the first admissible odd representative already lies in the first allowed segment. No trial of several translates is needed.

In particular \(F(0)=1\) exactly on odd \(d\), and \(F(0)=0\) on even \(d\). The ineligible residues \(d=1,L\) were excluded in the previous occupancy note. To decode on the coprime promise, spend one query on \(F(0)\). If it vanishes, \(L<A<2L\), and at starts \(2j\) for \(0\le j\le D\) positivity is just \(A<L+2j\); the left endpoint fails and the right endpoint passes without querying again. At most \(s\) counts identify the threshold. If \(F(0)=1\), then the reflected counts at starts \(-t\), \(0\le t\le D\), give \(F(-t)={\bf1}_{A<t}+{\bf1}_{A<L-t}\). The probe at \(-D\) determines the half-interval and then at most \(s-1\) counts recover the odd address. The output \(m=M A^{-1}\bmod Q\) identifies the multiplier. The [original noncoprime-branch test](riemann_lrc_raw_speed_one_optimal_full_decoder_20261210.md#3-identify-the-two-strata-before-decoding) uses at most two extra literal counts beyond the shared \(F(0)\) before following the coprime branch. This improves the additive budget; it does not resolve the optimal leading constant.

## The conditional occupancy table

For a random admissible \(m\) and independent uniform phase, retain the marks \(u=m/D,\ v=d/(2D)\) and parity. The parity-resolved inverse-rectangle count in the previous note makes \((u,v)\) uniform on the square in each parity asymptotically, with mass \(1/2\) per parity. The underlying tool is the [complete Kloosterman bound for modular hyperbolas](https://arxiv.org/abs/1103.2879); taking step-two intervals mod \(Q\) does not change the complete-frequency divisibility strata. Thus the single normalized address \(A/(2Q)\) tends to uniform on \([0,1]\), independently of \(u\): the odd rows cover the lower half and the even rows the upper half. In addition \(A\) certifies the exact triple-support gate \(Q<A<Q+D\).

Integrate out \(v\), but not \(u\), in the previous three normalized pair-moment terms. The odd branch has second binomial moment \(1/4-u/24\), the even branch \(1/4+u/8\). The triple moments are respectively zero and \(u/24\). Indeed the additional \(d<D\) contribution is \(uv(1-2v)\), with integral \(u/24\). Binomial inversion gives the following limiting kernels for outcomes \(0,1,2,3\):
\[
\begin{array}{c|cccc}
F(0)&0\text{ hits}&1\text{ hit}&2\text{ hits}&3\text{ hits}\\\hline
1&\frac14-\frac u{24}&\frac12+\frac u{12}&\frac14-\frac u{24}&0\\
0&\frac14+\frac u{12}&\frac12-\frac u8&\frac14&\frac u{24}
\end{array}
\]
A limiting kernel means joint convergence after restricting \(m/D\) to any fixed interval, not a pointwise claim about any single modular inverse. After averaging \(u\), the rows are \((11,26,11,0)/48\) and \((14,21,12,1)/48\). Thus one actual phase probe eliminates every 3-hit outcome on half the admissible multipliers, and precisely separates two finite answer laws that the full average conceals.

## Conditional on a triple hit, and the exact rate tail

The limiting triple phase mass of a given row with even \(d<D\) is \(uv(1-2v)\), with \(O(1/D)\) uniform error; other rows have mass zero. Under a uniformly sampled multiplier and phase **conditioned on observing three hits**, the density in the eligible square strip is therefore proportional to \(uv(1-2v)\). It factorizes:
\[
       m/D\Longrightarrow\mathrm{Beta}(2,1),\qquad
       d/D\Longrightarrow\mathrm{Beta}(2,2)
       \quad\text{independently}.
\]
For the second variable change to \(w=2v\): the normalized joint density is \(12u w(1-w)\) on the unit square. This is a Palm law of the observable, not the law of a multiplier selected merely for having any triple phase. The latter retains a uniform pair under the parity and half-window condition.

For the **unweighted** uniformly chosen multiplier, let \(Y\) be its limiting fraction of three-hit phases. There is an atom of mass \(3/4\) at zero. For \(0<y<1/8\), put \(b=\sqrt{1-8y}\). Integrating over \(u\) first gives
\[
 \Pr(Y>y)=\frac12\int_{(1-b)/4}^{(1+b)/4}
       \left(1-\frac{y}{v(1-2v)}\right)\,dv
  =\frac b4-y\log\frac{1+b}{1-b}.
\]
The continuous density is \(\log((1+b)/(1-b))\); near the top the upper tail is \(\frac{8\sqrt2}{3}(1/8-y)^{3/2}(1+o(1))\). The same limiting kernels and tails hold for integer starts: every affected width changes by at most one.

## Finite boards cannot attain the top as fast as the continuum suggests

Let \(Y_{\max}(D)\) be the maximum actual triple phase fraction. For any fixed \(\varepsilon>0\) and large \(D\),
\[
 D^{-2/3}\ll 1/8-Y_{\max}(D)\ll_\varepsilon D^{-1/3+\varepsilon}.
\]
To prove the lower bound it suffices to consider eligible rows with \(u\ge1/2\). Write \(a=D-m>0,\ b=d-D/2\). Exact modular multiplication gives
\[
       (2a+1)(4b-1)+4\equiv0\pmod Q .
\]
The integer left side cannot vanish, as \(2a+1\ge3\) is odd and would divide 4. If \(b=0\) its absolute size is smaller than \(Q\), also impossible. Thus \(a|b|\gg D\). The continuum loss is identically
\[
   1/8-uv(1-2v)=(1-u)/8+2u(v-1/4)^2
       \ \gg\ a/D+b^2/D^2 .
\]
If \(a\ge D^{1/3}\) the first term suffices; otherwise the product bound forces \(|b|\gg D^{2/3}\). The \(O(1/D)\) finite-row error is smaller. Above, take a rectangle with \(1-u\ll D^{-1/3+\varepsilon}\), \(|v-1/4|\ll D^{-1/6+\varepsilon/2}\), and retain even parity. Its area dominates the \(D^{-1/2+o(1)}\) normalized inverse-rectangle discrepancy, so a row exists and gives the upper bound. The two exponents differ; finding explicit good dyadic rows or a stronger thin-rectangle estimate is unresolved.

## Replay and relation to recent gap mixtures

Independently enumerating actual first atom addresses for all **1,685** coprime rows over the ten dyadic sizes 4 through 2048 agrees exactly with \(d+Q{\bf1}_{2\mid d}\). Exhausting the moment formulas through \(D=131072\) also verifies support, the mod-\(Q\) near-extreme congruence, and the conditional parity split. At \(D=131072\) a maximizing row has \((m,d)=(130797,68034)\) and triple fraction about \(0.12455053\). The replay uses the arrays of actual atom addresses from the first-atom decoder and the row moments from the occupancy note, comparing the smallest positive atom before averaging.

As in the [saturated-outer cycle-spectrum mixture](https://github.com/eliottcassidy2000/math/commit/438250b726e9ae71aa85cbcf3f5bf5167a05aa4c) and its [microcanonical gap law](https://github.com/eliottcassidy2000/math/commit/27e80a63), retaining a macroscopic mark before averaging changes the law. Here the visible phase probe is a parity selector and the rare-event conditioning is an explicit polynomial bias. The [near-half common-phase cutoff](https://github.com/eliottcassidy2000/math/commit/d703f930) is a different example of a rare output seeing something other than a bulk law; neither XOR mixing nor any Cayley Hamilton property is assumed in the Lonely Runner calculation.
