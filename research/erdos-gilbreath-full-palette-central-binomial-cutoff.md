# A central-binomial cutoff for the full-palette crown

**PROVED, in the finite crown model.** In the [sharp disconnected palette law](https://github.com/eliottcassidy2000/math/blob/4cf3e58b8d183ac3666739ca72ea77f38dcfa144/research/gilbreath-crown-both-disconnected-full-palette-frontier.md), take the full palette \(q=m\) and hold residual width \(L=K-2(m-1)\) fixed while varying \(m\). Put \(a=\lceil L/2\rceil,\ b=\lfloor L/2\rfloor,\ C=\binom Lb,\ D=ab\). For all sufficiently large \(L\), the balanced split is strictly optimal for \(4\le m\le C-D\), and concentration is strictly optimal for \(m\ge C-D+1\) (up to swapping the shore names). Thus the first losing palette is not the central binomial coefficient: the correction is exactly \(ab-1\) integer steps. This is a different variation from the [fixed-dimension variable-bonus transition](https://github.com/eliottcassidy2000/abstract-structures/blob/91bc8493d8dedb86c28204806217c8b928137abe/abstract-concepts/gilbreath-bonus-simplex-width-transition.md).

For \(L\ge5\), the cited move law leaves only concentration and balance. Write \(T(n)=\binom{m+n-1}{n}\). Balance wins iff
\[
 R(m)+(m-2)A(m)>m-1,\quad
 R=\frac{T(a)T(b)}{T(L)}
   =C\prod_{j=0}^{b-1}\frac{m+j}{m+a+j},\quad
 A=\frac{T(a)}{T(L)}
   =\prod_{j=0}^{b-1}\frac{a+1+j}{m+a+j}.
\]
At a tie replace \(>\) by equality. The product for \(R\) is the labeled interleaving count \(C\), times a survival factor for the shared Ferrers width. Dropping that factor would miss the integer correction.

**No reentry.** For real \(m\ge 2D\) and \(L\ge6\), \(R/(m-1)\) strictly decreases: its logarithmic derivative is at most \(D/m^2-1/(m-1)<0\). The other normalized term, \((m-2)A/(m-1)\), also strictly decreases: its logarithmic derivative is at most \(1/((m-2)(m-1))-b/(m+L-1)<0\). Below \(2D\), there is no earlier loss as \(L\) grows. For \(m<L\), moving from the concentrated split into \(v=1\) strictly improves it, since \(L>m-1\), so balance wins by the two-candidate law. For \(L\le m<2D\), \(\log(R/C)=-\sum_j\log(1+a/(m+j))\ge-D/m\ge-L/4\); hence \(R\ge C e^{-L/4}>2D\) for all sufficiently large \(L\), using \(C\ge2^L/(L+1)\).

**Locate the last integer.** For \(h=0,1\) set \(m=C-D+h\). Expansion of the rising factorials gives
\[
 \log(R/C)=-D/m+D(L-1)/(2m^2)+O(L^4/m^3).
\]
Indeed the first two differences between the sums of powers of \(0,\ldots,a-1\) and \(0,\ldots,b-1\) and that of \(0,\ldots,L-1\) are \(-D\) and \(-D(L-1)\). Exponentiating and substituting the displayed \(m\) yields
\[
 R-(m-1)=1-h+\frac{D(L-1-D+2h)}{2C}+O(L^6/C^2).
\]
The remaining term satisfies \((m-2)A\le m(L/m)^b\le L^3/m^2\). At \(h=0\) the sign is positive; at \(h=1\) the main nonzero term is \(D(L+1-D)/(2C)<0\), with both errors smaller in magnitude for large \(L\). Monotonicity and the small-\(m\) bound then prove the cutoff.

**Exact spot checks, not the asymptotic proof.** The endpoint signs are \((+,-)\) at \(L=7\) and at every \(9\le L\le90\), using the integer comparison \(T(a)(T(b)+m-2)-(m-1)T(L)\) at \(m=C-D,\ C-D+1\). The small cases are genuine exceptions: at \(L=6\) balance and concentration tie at \(m=12\); at \(L=8\) the transition is from balance at 53 to concentration at 54. At \(L=10,12,16\) the last balanced palettes are respectively \(227,888,12806\), rather than \(252,924,12870\). Read the product as a finite arithmetic-tensor width law; it makes no assertion about consecutive-prime tapes or the Gilbreath conjecture.
