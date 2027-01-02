# Removing wider strips at a single radius

**PROVED.** In the [signed order-160 test](../cassidy_six_20261229/SHIFTS.md) for $M\le R\le M^{1.03}$ increase the width of every deleted ratio strip from $M^{9/16}$ to
$$
                                H=M^{19/32}.
$$
The saving is pointwise and also controls close pairs between [aligned disjoint prime lists](SPARSE.md). Counting alone allows a pair cost $M^{3/32+o(1)}$. The signed estimate is subpower. Cancellation among surviving pairs is **OPEN**.

## Spacing of short differences

For $1\le Q\ll\sqrt A$ take the multiset
$$
             x_{a,q}=(\sqrt{a+q}-\sqrt a)\sqrt A/Q,
                     \qquad a\asymp A,\quad q\asymp Q
$$
on positive integers. For $Z\ge1$ the number of ordered pairs at distance $O(1/Z)$ is
$$
        \ll A Q+Q^6/A+A^2Q^2/Z.                                      \tag{1}
$$
All range constants are fixed. Put $w=\sqrt{a+q}-\sqrt a$. Then $4a+2q=q^2/w^2+w^2$. For a nearby pair write primes for the second variables. We have $|w-w'|\ll Q/(\sqrt A Z)$. With $g=(q,q')$ the integer
$$
 k=q'^2(4a+2q)-q^2(4a'+2q')=(q'^2-q^2)w^2+O(Q^2 A/Z)
$$
is divisible by $g^2$. For $q\ne q'$ the main term has size comparable to $D=|q-q'|Q^3/A$ and derivative in $a$ of magnitude comparable to $D/A$. Put $E=Q^2A/Z$. There are $O(1+(D+E)/g^2)$ possible $k$. For fixed $k$, $a$ lies in one residue class modulo $q^2/g^2$ if soluble, and in an interval of length $O(A\min(1,E/D))$. It determines $a'$. Multiplication gives at most a constant times
$$
           1+(D+E)/g^2+A g^2/Q^2+A E/Q^2 .
$$
For $q=q'$ use $O(A+A^2/Z)$ directly. Sum using $\sum_{q,q'\asymp Q}(q,q')^2\ll Q^3$, by summing over divisors. The term $Q^4 A/Z$ is absorbed since $Q^2\ll A$. This proves (1). Bounding the small $w^2$ term only by size loses the short interval for $a$.

For two bounded real lists $x_i,y_j$ of lengths $N_1,N_2$ and separate coefficients of modulus at most one, the bilinear sum with phase $Z x_i y_j$, divided by $N_1N_2$, has absolute value at most
$$
         C\sqrt{Z P_1 P_2},                                          \tag{2}
$$
where $P_i$ are the fractions of ordered pairs within $1/Z$ in each list. Sort each list into bins of width $1/Z$, writing $Zx_i=m+u$, $Zy_j=n+v$ with $0\le u,v<1$. Expand the exponentials of $(n/Z)u+(m/Z)v+uv/Z$ by Taylor series with uniform absolutely summable majorants. Each term leaves bin coefficients bounded by occupancies up to the summable factors. The matrix $e(mn/Z)$ on $O(Z)$ consecutive indices has norm $O(\sqrt Z)$, where $e(z)=\exp(2\pi i z)$. Indeed sample the trigonometric polynomial in $n$ at $m/Z$ modulo one. Intervals of radius $1/(3Z)$ have bounded overlap. The local mean of the squared modulus plus the integral of twice the modulus times the derivative modulus bounds each sample square. Sum and use Parseval. The squared occupancies now prove (2).

## Divisor factors and the target norm

Use the notation of [the previous Fourier estimate](../cassidy_six_20261229/SHIFTS.md#1-a-fourier-estimate-for-one-slot). Put $g=r_2/4$, $\phi$ the smooth band profile and $\mathcal D_H$ the Dirichlet kernel with frequencies through $\lfloor H\rfloor$. For any positive integer $d$, nonzero integer $v$, and
$$
                       M^{5/8}\le |t|\le M^{209/200},
$$
we prove
$$
 \left\|\sum_{m=dn}g(n)\phi(m/M)m^{-3/4}
              e(t\sqrt m+v\theta m)\right\|_{L^2(|\mathcal D_H|\,d\theta)}
                 \ll_\epsilon M^\epsilon d^{-3/4}.                  \tag{3}
$$
Integrate on the unit circle. We prove it with the Fejér kernel of any order through $4H$. Those at dyadic orders majorize the absolute Dirichlet kernel up to a constant by summation, as in the previous proof.

Use $g(n)=\sum_{ab=n}\chi_{-4}(a)$. Divide smoothly into two regions using a smooth $W$ with $W(x)+W(1/x)=1$, zero for $x\ge2$ on the positive axis, relabeling so $a\ll b$. The character may be on either factor. Use smooth dyadic cutoffs $a\asymp A,b\asymp B$ with $A\ll B$, $AB=M/d$, absorbing fixed factors. Apply Cauchy in $a$ with cost $O(A)$ before expanding the square. Put $b'=b+h$. The Fejér weight at order $P$ is $(1-|vdah|/P)_+$. The diagonal costs
$$
                   O(M^{-3/2} A^2 B)\ll d^{-3/2}.
$$
The two signs of $h$ are conjugate. For $h\asymp J$ positive, $J\ll J_0=B M^{-1/2+\delta}$ where $\delta=3/32$. The contribution to the upper bound is at most a constant times
$$
        M^{-3/2} A^2 B J\,|\mathcal S|
                  =M^\delta d^{-2}(J/J_0)|\mathcal S|,              \tag{4}
$$
where $\mathcal S$ is the sum divided by $ABJ$ over $a,b,h$, with phase
$$
                     t\sqrt{da}\,(\sqrt{b+h}-\sqrt b).
$$
Remove $M^{-3/4}$ per slot, retaining both smooth weights, characters, dyadic cutoffs and the Fejér weight.

For the bilinear step these weights are an absolutely summable combination of a function of $a$ times a function of $(b,h)$, each bounded by one. Take the Fourier series in $a/A$ on a fixed larger interval after smooth localization, leaving any character on $a$ outside the expansion. The coefficients are uniformly $O((1+|k|)^{-2})$ because the first derivative has bounded total variation, including the single bend of the Fejér weight. The scaled slope $|vdh|A/P$ is bounded whenever the cutoff can be nonzero.

Write $\xi=\log_M d$, $s=\delta-\xi/2$. By (4) the trivial estimate suffices for $s\le0$ or $J\le J_0 M^{-s}$. It remains to save $M^{-s}$ in $\mathcal S$ when $0<s\le3/32$ and $J_0 M^{-s}<J\ll J_0$.

## Keeping both differences

Write $\alpha=\log_M A$, $\beta=\log_M B$, $\tau=\log_M|t|$, so $\alpha+\beta=1-\xi$. Fixed factors at dyadic boundaries change exponents by $O(1/\log M)$ and are harmless. When $3\beta\ge\tau+\delta+6s$, sum first in $b$, splitting into four residue classes and using partial summation. The phase parameter $G=|t|\sqrt M J/B$ satisfies
$$
         M^{5/8}\ll M^{\tau+\delta-s}\ll G\ll M^{\tau+\delta}\le B^3 M^{-6s}.
$$
Each derivative of order $i\ge1$ in the longer variable has fixed sign and size comparable to $G/B^i$ by the mean value theorem. The [third derivative estimate](../cassidy_near_zero_20261229/ARITH.md#unconditional-cancellation-of-small-numerators) gives $G^{1/6}B^{-1/2}+G^{-1/6}\ll M^{-s}$ in the normalized sum.

Otherwise
$$
            \alpha>1-(209/200+7\delta)/3=:\alpha_0>0.432,
            \qquad \beta<0.568 .
$$
Use the separated weights. Cauchy in $(b,h)$ and the shift inequality for $a$ with $Q\asymp M^{2s}$ bound $|\mathcal S|^2$ by a constant times $1/Q$ plus the absolute value of the **sum** of the shifted correlations with triangular weights, averaged over positive shifts $q\le Q$. In detail extend the $a$-sequence by zero and apply Cauchy to its sum of $Q$ translates, with common support of length $O(A)$, before expanding the square. Sum these squares over $b,h$ before taking absolute values. The new phase is exactly
$$
            t\sqrt d\,(\sqrt{a+q}-\sqrt a)(\sqrt{b+h}-\sqrt b).
$$
Weights on $(a,q)$ and $(b,h)$ stay separate.

At $q\asymp Q'\le Q$, put $Z=|t|d Q'J/\sqrt M=G Q'/A$. We have $Z\gg1$ since $G\gg M^{5/8}$ and $A\ll\sqrt M$. By (1) and (2) this block in the squared bound costs at most a constant times
$$
 \frac{Q'}Q \sqrt{Z
     \left(\frac1Z+\frac1{A Q'}+\frac{(Q')^4}{A^3}\right)
     \left(\frac1Z+\frac1{BJ}\right)} .                              \tag{5}
$$
Indeed $Q^2\ll A$ and $J^5\ll B^2$ by the bounds on $\alpha,\beta$, so the $J^6/B$ error is absorbed. The square of (5) is nondecreasing in $Q'$ term by term. Put $Q'=Q$.

All six terms under the square root are $O(M^{-4s})$.

* $Z\gg M^{\tau+\delta+s-\alpha}\ge M^{3\beta-5s-\alpha}$ in this case, with $3\beta-\alpha\ge1-\xi\ge9s$ up to fixed factors.
* $AQ\gg M^{4s}$ and $BJ\gg M^{2\beta-1/2+\delta-s}\gg M^{4s}$ since $\beta\ge(1-\xi)/2$ up to endpoint factors.
* $Q^4/A^3\ll M^{-4s}$ because $4s\le\alpha$.
* $Z/(AQBJ)=|t|d^2/M^{3/2}\le M^{-4s}$.
* The last term is the preceding one times $Q^5/A^2$. Its exponent after adding $4s$ is at most $209/200-3/2+2\xi+14s-2\alpha_0<0$.

Thus (5) costs $O(M^{-2s})$ and the diagonal of the shift inequality costs the same. Summing dyadic blocks and taking square roots proves (3).

## Consequences for signed gap counts

For $f[D]$ the squarefree split-prime coefficient restricted to multiples of $D$ from [the preceding strip argument](../cassidy_six_20261229/SHIFTS.md#1-a-fourier-estimate-for-one-slot), the absolute Euler convolution there and (3) give the same norm bound $O_\epsilon(M^\epsilon D^{-3/4+\epsilon})$. Thus for one strip $|vm-un|\le H$ the signed product of two slots with divisor conditions $D,E$ costs $O_\epsilon(M^\epsilon/\sqrt{DE})$ by the Dirichlet integral and Cauchy. Both signs on either square root are permitted.

Here are the changes needed in [the simultaneous removal proof](../cassidy_six_20261229/SHIFTS.md#3-removing-the-contacts). Keep the same list of reduced ratios supported on $2,5$. Strips with $\max(u,v)\le M^{1/8}$ are disjoint since $H/M\ll M^{-13/32}$ while distinct fractions have spacing at least $M^{-1/4}$. Strips at larger heights, including intersections, cost $O_\epsilon(M^\epsilon/\sqrt{DE})$ by the absolute estimate there since $\delta<1/8$. The crude bound at arbitrary times is $M^{\delta+o(1)}/\sqrt{DE}$.

For $DE\le H^2$ the squared $L^2$ norm of off-diagonal pairs in the old measure $\sqrt M W_*(t/R)\,dt/R$ costs $M^{-1/2+2\delta+o(1)}/(DE)$ by the same spacing calculation $M^{1/2}H(MH/(DE))M^{-3}$. For larger $DE$ or the diagonal the direct bound in that proof applies. In the 80th power the two tails outside the range of (3) cost, after removing $(DE)^{-40}$,
$$
 M^{1/2+80\delta+o(1)}\left(M^{-27(1-5/8)}+
                     M^{-600(209/200-1.03)}\right)=o(1).
$$
The exponent for any connected component of size $l\ge3$ is now $(2-l)/4+(l-1)\delta+l/320<0$, decreasing from its value at three. The [inversion and absorption](../cassidy_six_20261229/SHIFTS.md#4-why-this-gives-the-stated-equivalence) therefore apply unchanged. This retains the common smooth averaging and all prime and scale conditions in that test.

The [rational calculation](stripcheck.py) records the exponent comparisons and a finite spacing probe. Run `python3 -B stripcheck.py | diff -u stripcheck.out -`. The uniform result uses the proof above.

## An actual short interval in radius

There is a second form of (3). Replace the linear twist by $e(u\sqrt m)$ and the measure in $\theta$ by $W_0(u/L)\,du/L$ with $L=M^{-3/32}$. Choose $W_0$ nonnegative Schwartz, at least one on $[-1,1]$, with smooth compactly supported Fourier transform. The squared modulus of the inverse transform of a sufficiently narrow bump about zero, times a suitable constant, works.

In the expansion after Cauchy in $a$ the Fejér weight becomes
$$
            \widehat W_0\big(\pm L\sqrt{da}(\sqrt{b+h}-\sqrt b)\big).
$$
Its support gives precisely $|h|\ll B/(L\sqrt M)=J_0$. On dyadic blocks the argument has bounded scaled derivatives in both $a$ and $b$ wherever the weight varies, since $\sqrt{b+h}-\sqrt b=h/(\sqrt{b+h}+\sqrt b)$. The separation and derivative estimates therefore apply with no change of exponent. In particular for the actual smooth disk sum, taking $d=1$ gives
$$
 \boxed{\quad
 \int_{t-M^{-3/32}}^{t+M^{-3/32}} |S_M(s)|^2 ds
                         \ll_\epsilon M^{-3/32+\epsilon}.\quad}       \tag{6}
$$
More precisely the estimate is valid for each dilation in (3), with an extra factor $d^{-3/2}$ on the right. The interval still covers order $M^{13/32}$ natural resolution lengths $M^{-1/2}$. Even a single value of height $M^{1/80}$ persisting for one such length would cost only $M^{-19/40}$, below the upper bound in (6).
