# A sublinear exponent for the randomized Gilbreath forecast register

In the fair-parity iid cap-two fold, fix any observation cut. Histories at the cut may choose any mixture of a common bank of future laws, and we require total-variation error at most \(\epsilon\) uniformly in histories, for the **entire** future. The bank may depend on the cut; this is not a time-homogeneous online generator. The [common-information converse](https://github.com/eliottcassidy2000/math/commit/33dd8733cf57bcc8e9de558085e97a7f566cfd4d) improves the lower exponent. Here the upper exponent drops strictly below the deterministic exponent one.

Set \(q_*=\min(q,1-q)\), where \(q=\mathbb P(X=2\mid X\ {\rm even})\in(0,1)\setminus\{1/2\}\), and put
\[
 T(q_*)=\frac{2-3q_*}{1-q_*},\qquad
 \beta(q_*)=\frac{2}{3-\log_2 T(q_*)}.
\]
A bank of size \(\operatorname{poly}(\log(1/\epsilon))\,O(\epsilon^{-\beta(q_*)})\) suffices uniformly at every cut. At \(q=1/4\), \(T=5/3\) and \(\beta=0.88376915\ldots\), giving the exponent interval \([0.609526\ldots,0.883770]\) there. No matching lower bound for this construction is asserted.

## A common bank for every row of a binary noise channel

Write \(q=q_*\) for the rest of the argument. Choose \(a=(1-\sqrt{1-2q})/2\), so \(2a(1-a)=q\). Let \(W_a\) and \(W_q\) be the product binary channels on j bits. For uniform \(Z\in\{0,1\}^j\), the convolution identity gives
\[
 \mathbb E_Z[\,2^j W_a(x\mid Z)W_a(y\mid Z)\,]=W_q(y\mid x)
\]
for every fixed x,y. Sample M independent centers. The state laws are the \(W_a(\cdot\mid Z_i)\); for a given x assign provisional nonnegative weights \(2^j W_a(x\mid Z_i)/M\). Denote the resulting unnormalized row by U_x. Cauchy–Schwarz against the true row and the independent-sample variance bound yield
\[
 \mathbb E\|U_x-W_q(\cdot\mid x)\|_1
 \le
 \left\{\frac1M\sum_y
 \frac{\mathbb E[(2^j W_a(x\mid Z)W_a(y\mid Z))^2]}{W_q(y\mid x)}\right\}^{1/2}
 = (T^j/M)^{1/2}.
\]
The one-bit equal and unequal contributions are \(2(a^4+(1-a)^4)/(1-q)\) and \(4a^2(1-a)^2/q\). Their sum simplifies to T, and independence multiplies across bits.

With \(M=\lceil 4 T^j/\delta^2\rceil\), a list succeeds for any given x with probability at least one half in the test \(\|U_x-W_q\|_1\le\delta<1\). Normalizing its weights changes L1 by at most another \(\delta\), so the resulting TV error is at most \(\delta\). Sample \(j+1\) independent lists. A union bound over all \(2^j\) input words gives positive probability that every word has a successful list. Take the union of those lists as a **single common bank**, using only a successful list's entries for each x. Thus the j-bit channel needs at most
\[
 \min\{2^j,\ (j+1)\lceil 4T^j/\delta^2\rceil\}
\]
states, including the option of storing each true row separately. No shared external randomness is required after fixing the bank. If the original q exceeds one half, a deterministic complement of the output turns it into the q_* channel.

## Spend accuracy according to the gate probability

Use the [arbitrary-cut conditional product chart](https://github.com/eliottcassidy2000/math/commit/1ab99d0cf03485bb18eaee25c9085c419e9a335f). For a live history, the index J of the first future 1 has law \(2^{-j-1}\), independent of the history. Given \(J=j\), inverse triangular Pascal on the preceding j even outputs gives exactly a j-bit product binary channel with a past-dependent input. The suffix after the 1 is fair and history independent. Every j-bit bank law can therefore be encoded forward by the same Pascal map, followed by 1 and the fair suffix, without changing conditional error.

Let \(L=\lceil\log_2(2/\epsilon)\rceil\). Ignore all \(J\ge L\) as a single tail state of weight \(2^{-L}\), paying at most \(\epsilon/2\); add the exact already-closed forecast as another state. For \(j<L\) use \(\delta_j=\epsilon 2^j/L\), with sufficiently small \(\epsilon\) so \(\delta_j<1\). The layer error paid is at most \(2^{-j-1}\delta_j=\epsilon/(2L)\). The history is permitted to choose a mixture on the disjoint union of the layer banks, giving each its fixed mass \(2^{-j-1}\); within each bank it uses the successful normalization.

Writing \(N=\log_2(1/\epsilon)\) and \(e=\log_2 T\), the exponent in the state-count contribution at \(j=tN\), up to polynomial factors, is at most \(\min\{t,2-(2-e)t\}\). Its maximum on \(0\le t\le1+O(1/N)\) is the intersection \(2/(3-e)\). This is strictly less than one since \(0<e<1\). Approximating every gate length at the same conditional accuracy would miss this balance.

## The symmetric split is optimal for the one-bit second moment

This distinguishes the preceding calculation from an arbitrary choice of a latent representation. Suppose the desired one-bit joint law has fair marginals and correlation \(\rho=1-2q>0\). Allow any latent alphabet \(Z\) making \(X,Y\) conditionally independent. Write \(A=\mathbb E[(-1)^X\mid Z]\) and \(B=\mathbb E[(-1)^Y\mid Z]\); in particular \(\mathbb E AB=\rho\). The average of the two rowwise second-moment coefficients, with the input row taken uniformly, is
\[
 \sum_{x,y}\frac{\mathbb E[\mathbb P(X=x,Y=y\mid Z)^2]}{\mathbb P(X=x,Y=y)}
 =\frac{\mathbb E[(1+A^2)(1+B^2)]-4\rho^2}{1-\rho^2}.
\]
For the equality expand the four sign pairs in \((1+xA)^2(1+yB)^2/[4(1+\rho xy)]\), \(x,y\in\{-1,1\}\). The worst row is at least this average. Now \(A^2+B^2\ge2|AB|\) and \(\mathbb E[A^2B^2]\ge(\mathbb E AB)^2=\rho^2\), so this coefficient is at least \((1+2\rho-3\rho^2)/(1-\rho^2)=(1+3\rho)/(1+\rho)=T\). Since \(0<\rho<1\), equality forces \(A=B=\pm\sqrt\rho\) almost surely, with the two signs balanced by the fair marginals. The symmetric split therefore minimizes this worst-row coefficient over **all** one-bit latent alphabets. This is optimality of the second-moment ingredient, not a converse for arbitrary banks or correlated block factorizations.

**Context.** The latent product channel is related to [Wyner's common-information construction](https://doi.org/10.1109/TIT.1975.1055346) and [Cuff's channel synthesis](https://arxiv.org/abs/1208.4415), but the bound uses the explicit second moment above and a finite union bound, not an unquantified asymptotic soft-covering claim. The [deterministic register](https://github.com/eliottcassidy2000/math/commit/6e24b7890ecc16780e9ba74c22de0a10573f78d4), the [online uniform conditional threshold](https://github.com/eliottcassidy2000/math/commit/221cda6704dc444b3ca4ee96242f54ef934be433), and the [single-stage finite Hankel certificate](https://github.com/eliottcassidy2000/math/commit/3610dbd05e71effaecfad5e263958603761872d5) price different resources. No law for the consecutive-prime inputs is assumed.
