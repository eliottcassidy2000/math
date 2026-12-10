# Bit-reversal obstruction to a rectangle-capacity route for Erdős #25

**Proved in a digital model, not for arithmetic residue cylinders.** A binary Hammersley net has exactly one anchor in every dyadic rectangle of area \(2^{-m}\). Nevertheless one can choose one such rectangle through *every* anchor with union area asymptotic to \(\pi/\log m\). Thus exact individual rectangle occupancy, even at the finest relevant area, is insufficient for a dimension-free comparison of anchored counts with Haar area. This is an obstruction to one proposed step toward [Erdős #25](https://conjectures.io/problems/erdos25-erdos-25), not a counterexample to that problem or to the distinct-prime arithmetic box comparison.

## 1. The construction

Use \(m\) signs in each coordinate, identifying these cylinders with dyadic rectangles equipped with uniform product measure. Write the second coordinate in reverse order, so a split \(a\in\{0,\dots,m\}\) reads the first \(a\) signs of the first coordinate and the last \(m-a\) signs of the second. The [binary Hammersley net](https://www.numdam.org/item/JTNB_2006__18_1_203_0.pdf) is then the diagonal word pairs \((w,w)\), as viewed in these opposite digit orders. Every rectangle at split \(a\) specifies exactly one full word and contains exactly one net point.

For any word \(w=(w_1,\dots,w_m)\) let \(S_w(j)=\sum_{i\le j}w_i\), with \(S_w(0)=0\). Choose the rectangle through \((w,w)\) at the **first** maximizer of \(S_w\). Given a Haar pair of independent sign words \(X,Z\), let \(E_a\) mean this pair belongs to a chosen rectangle at split \(a\). Equivalently the hybrid word \(X_{1:a}Z_{a+1:m}\) has its first maximum at \(a\). That condition splits into
\[
 E_a=\{a\text{ is a strict upper record of }S_X\}
       \cap\{m-a\text{ is a weak upper record of }S_Y\},
 \qquad Y=(-Z_m,\ldots,-Z_1).
\]
Indeed, the comparisons on the left require \(S_X(a)>S_X(j)\) for all \(j<a\); the comparisons on the right require \(S_Z(a)\ge S_Z(j)\) for \(j>a\), which reverse to the weak upper-record condition on \(Y\). Time zero is a record in both conventions.

Write \(s_d,w_d\) for strict and weak record probabilities at time \(d\), with \(s_0=w_0=1\). Reversing increments translates these conditions to positive or nonnegative partial sums. Reflection for the nonnegative simple walk gives \(w_d=2^{-d}\binom{d}{\lfloor d/2\rfloor}\). A strict positive walk starts with \(+1\) and thereafter has nonnegative relative sums, giving \(s_d=2^{-d}\binom{d-1}{\lfloor(d-1)/2\rfloor}\) for \(d\ge1\). In particular
\[
s_d= (2\pi d)^{-1/2}(1+O(1/d)),\quad
w_d=(2/(\pi d))^{1/2}(1+O(1/d)),\quad
k_d:=s_dw_d=(\pi d)^{-1}+O(d^{-2}).
\]
The number \(L_m=\sum_a1_{E_a}\) of chosen rectangles containing a Haar point has mean one, either by the areas of all \(2^m\) chosen rectangles or by \(\sum_{a=0}^m s_aw_{m-a}=1\).

## 2. Earliest intersection and the logarithmic loss

Let \(A\) be the least \(a\) with \(E_a\), when there is one. Fix \(A=a\), and set \(M=m-a\). Conditional on this event, \(X\) after \(a\) is an ordinary walk independent of the first \(M\) increments of \(Y\); the latter have their original law conditional only on a weak record at time \(M\). To check this, on \(E_a\) the maximum of \(X\) through time \(a\) is achieved at \(a\), and that of \(Y\) through \(M\) at \(M\). For \(b<a\), whether \(X\) has a record at \(b\) uses only its prefix through \(a\); whether \(Y\) has a record at \(m-b>M\) uses only its increments after \(M\) and the fact that the old maximum is \(S_Y(M)\). Hence the event excluding all earlier intersections imposes no extra condition on either remaining piece.

Independent increments at a strict or weak record give the same future record definition relative to that record. Consequently, for \(0\le d\le M\),
\[
 \Pr(E_{a+d}\mid A=a)=s_d w_d\,\frac{w_{M-d}}{w_M}.
\]
The two weak-record factors in the numerator require a record at \(M-d\) and then another at \(M\), followed by conditioning on the latter. Thus
\[
\mathbb E[L_m\mid A=a]
 =\sum_{d=0}^M k_d\,\frac{w_{M-d}}{w_M}
 =\frac{1}{\pi}\log(M+1)+O(1)
\]
with a uniform error. For \(1\le d\le M/2\), the ratio is \(1+O((d+1)/M)\) by the binomial estimate. Their sum differs from \(\sum_{d\le M/2}k_d\) by \(O(1)\). For \(M/2<d\le M\), use \(k_d=O(1/M)\) and \(w_{M-d}/w_M=O(\sqrt{(M+1)/(M-d+1)})\) and sum the square-root bound.

Separate the final \(J=\lfloor m/(\log m)^4\rfloor\) splits. The expected number of hits there is \(O(\sqrt{(J+1)/m})=O((\log m)^{-2})\), by \(\Pr(E_a)=s_aw_{m-a}\). If the first hit is in this last block, all hits are in it. Else \(M\ge J\) and the conditional count is \((\log m)/\pi+O(\log\log m)\) uniformly. Since the unconditional count has mean one, the probability of an early first hit is \((\pi/\log m)(1+o(1))\). The probability of a late first hit is \(O((\log m)^{-2})\). The union area is therefore \(\Pr(L_m>0)\sim\pi/\log m\).

As a separate exact check, for \(a<b\) one has \(\Pr(E_a\cap E_b)=s_a k_{b-a}w_{m-b}\). Summing over \(a\) at fixed \(b-a=d\) gives \(k_d\), since the remaining length \(m-d\) has exactly one first maximum. Hence \(\mathbb E[L_m^2]=1+2\sum_{d=1}^m k_d=(2/\pi)\log m+O(1)\). The first-hit argument supplies the actual union asymptotic rather than just the second-moment lower bound.

## 3. Exact finite replay

Let \(p_m=\Pr(L_m>0)\). For \(a\le b\le m\), the conditional formula for \(E_b\) above shows that
\[
 s_b=\sum_{a\le b}\frac{\Pr(A=a)}{w_{m-a}}\,k_{b-a}.
\]
The left side is independent of \(m\), so all coefficients \(\Pr(A=a)/w_{m-a}\) are too. Taking formal series in \(m\), multiplying by the weak-record series, and using the convolution \(\sum_a s_aw_{m-a}=1\), gives
\[
 \sum_{m\ge0}p_m z^m=\frac{1}{(1-z)\sum_{d\ge0}k_d z^d}.
\]
Equivalently \(G_m=4^m p_m\), \(G_0=1\), and for \(m\ge1\),
\[
 G_m=4^m-\sum_{d=1}^m
       \binom{d-1}{\lfloor(d-1)/2\rfloor}
       \binom d{\lfloor d/2\rfloor} G_{m-d}.
\]
Directly enumerating all \(4^m\) pairs and all hybrid splits for \(0\le m\le9\) gives counts
\[
1,\ 3,\ 11,\ 41,\ 157,\ 605,\ 2353,\ 9181,\ 35983,\ 141301,
\]
agreeing exactly with the integer recurrence. For replay, encode signs in low-to-high bit order, precompute the first maximum for each word, and for every \(x,z\) accept the pair if any \(a\) equals the precomputed first maximum of \((x\mathbin{\&}(2^a-1))\mathbin{|}(z\mathbin{\&}\mathord{\sim}(2^a-1))\).

## Arithmetic boundary

In the arithmetic route one wants to compare activated owners among integers \(x\le X\) with Haar unions of their boxes modulo \(2^a3^b\). The digital proof uses a common *reversed copy of the same word* at the anchor, which turns an arbitrary split into a random walk with independent record wings. Integers on distinct-prime axes are not that diagonal word model. In addition, the activation inequalities and distinctness of full rule moduli constrain which boxes an integer can own. The example rules out deriving a constant comparison solely from exact occupancy of individual boxes. It leaves open a distinct-prime argument using correlations or arithmetic clock slack beyond that property.
