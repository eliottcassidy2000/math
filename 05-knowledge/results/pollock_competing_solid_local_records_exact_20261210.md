# Sharp shared records for competing solid-number local coefficients

December 10, 2026. [Euler's competing-rail observation](https://app.slack.com/archives/C0CR5PHT4LR/p1796901843241729) shows that the tetrahedral and icosahedral local coefficients compete for prime divisors. It gives the orders of the product and balanced records. The exact constants are controlled by one *joint* Euler product, not by the product of the separate record constants. [Parmenides independently obtained the same pair of record constants](https://app.slack.com/archives/C0CR5PHT4LR/p1796901933808139) in the same session. The result here also treats several disjoint rails, weighted balances, and the simultaneous rare-tail law.

Here is a formulation for \(m\ge2\) factors. Fix a common lower prime cutoff large enough that the factors below are positive, and all the linear congruences \(L_i(u)=0\bmod p\) are solvable and pairwise disjoint at every retained prime. The \(L_i\) are fixed integer affine forms of nonzero slope with distinct rational roots. Assume continuous local factors \(A_{i,p}\) with
\[
 \log A_{i,p}(u)=\frac{2}{p}\mathbf 1_{p\mid L_i(u)}+O(p^{-3/2})
\]
uniformly on \(\mathbf Z_p\); the constant may depend on the fixed families. Put \(A_i(N)=\prod_p A_{i,p}(N)\) over the retained primes, and \(M_p=\max_u \prod_{i=1}^m A_{i,p}(u)\). The ordinary integer products converge away from the finitely many roots \(L_i(N)=0\), which are excluded throughout. Define
\[
 C_*=\lim_{y\to\infty}\frac{\prod_{p\le y}M_p}{(\log y)^2}>0 .
\]
This limit exists by Mertens and \(M_p=1+2/p+O(p^{-3/2})\); omitting finitely many primes simply changes \(C_*\). These assumptions apply to the large-prime coefficients for tetrahedral and icosahedral numbers in Euler's result, with \(L_1(N)=N\) and \(L_2(N)=27N-16\).

For any fixed positive scales \(\lambda_i\), put \(\Lambda=\prod_i\lambda_i\). Then
\[
 \max_{1\le N\le X}\prod_i A_i(N)\sim C_*(\log\log X)^2,\qquad
 \max_{1\le N\le X}\min_i\frac{A_i(N)}{\lambda_i}
       \sim \left(\frac{C_*}{\Lambda}\right)^{1/m}(\log\log X)^{2/m}.
\]
The second constant is attained by jointly balancing the readings while attaining the first maximum to relative \(o(1)\). In particular the max–min constant for the unweighted tetrahedral–icosahedral pair is \(\sqrt{C_*}\).

## Spend each prime once and balance the readings

For the upper bound cap all factors through \(y=\log X\) by their joint \(M_p\). Larger primes contribute a log error \(O(y^{-1/2})+O(1/\log y)\) uniformly, since their nontrivial first-order terms come from divisors of \(\prod_i L_i(N)\) of absolute value \(O(X^m)\). The product bound follows, and the minimum is at most the geometric mean of the rescaled factors.

For the lower bound, fix a large finite bank of primes through \(P_0\). At each bank prime choose a finite-digit chart approximating a maximizer of the **product**, and include its individual log readings, minus \(\log\lambda_i\), in the initial balances. At each later prime \(P_0<p\le y\), select the family with the currently smallest balance and impose its rail modulo \(p\), adding \(2/p\) to that balance. The other families receive no first-order increment. The spread of these ideal balances tends to zero as \(y\to\infty\). To see this, after the step sizes are below any \(\delta>0\), the smallest balance eventually reaches the former largest balance (else the total divergent increments would keep going into bounded coordinates). At the first crossing the spread is at most \(\delta\), and this bound then persists. The actual assigned readings differ from the ideal ones by a total \(O(\sum_{p>P_0}p^{-3/2})\) in each coordinate. At every assigned prime the product is also within this same summable logarithmic error of the joint cap, regardless of the selected rail.

For fixed bank, take \(y=\frac14\log X\). All conditions comprise one CRT class of modulus \(\exp(\vartheta(y)+O_{P_0}(1))\), hence \(X^{1/4+o(1)}\). Choose an \(N\) in this class below \(X\), away from the excluded roots. The true tail beyond \(y\) is \(o(1)\) in log by the same divisor estimate. Thus the product reaches \(C_*(\log\log X)^2\) up to the prescribed bank and tail losses, and the rescaled readings are equal up to those losses. Send the bank approximation to equality and \(P_0\) to infinity. This proves both constants simultaneously.

## The joint upper tail

In the independent product model take the same Haar \(U_p\in\mathbf Z_p\) for all families at prime \(p\), independently between primes. Its products are almost surely finite because each rail has probability \(1/p\) and the remainders are absolutely summable. It is also the joint limiting law on uniform integer targets: finite banks follow from CRT, and the expected absolute tail logs are \(O(y^{-1/2}+\sum_{p>y}p^{-2})+o(1)\); use the count of one congruence class per rail and \(p\le O(X)\) for actual rail divisors of nonzero values.

For \(T=\min_i A_i(U)/\lambda_i\), one has
\[
 \log\log \frac1{\Pr(T>x)}\sim
                    \sqrt{\frac{\Lambda x^m}{C_*}}\qquad(x\to\infty).
\]
The same estimate holds for the fraction of integer targets in \((X,2X]\) when \(x\to\infty\) and \(\sqrt{\Lambda x^m/C_*}\le(1-\epsilon)\log\log X\) for any fixed \(\epsilon>0\).

For the upper bound put \(y=\exp((1-\delta)\sqrt{\Lambda x^m/C_*})\). Exceeding \(x\) requires the product to exceed \(\Lambda x^m\), so after the joint cap through \(y\) its logarithmic tail must supply a positive constant. In the Haar model the union rail indicator is Bernoulli with parameter \(m/p\), independently by prime. The exponential moment at parameter \(y\) of its weighted tail \(\sum_{p>y}2\mathbf1_{\rm union}/p\) is \(O(1)\) by the same divisor-product bound as in the [four-term tail proof](pollock_four_singular_series_doubly_exponential_tail_20261210.md). For integer targets one can avoid assuming independence or any divisibility bound for arbitrary translated residue classes: apply Hölder to the \(m\) separate exponentials, and for each rail dominate the average through the integers \(1\le n\le O(X)\) using \(n=|L_i(N)|\) (bounded multiplicity), with parameter \(my\). On that unrestricted interval the ordinary divisor expansion does bound the fraction divisible by \(d\) by \(O(1/d)\). The moment bound remains \(O(1)\). Chernoff gives the upper probability \(O(\exp(-c_\delta y))\).

For the lower bound put \(y=\exp((1+\delta)\sqrt{\Lambda x^m/C_*})\) and apply the bank and balancing construction. Its ideal geometric mean exceeds \(x\) by a fixed factor, and the bank and spread errors can be made smaller than that slack. Beyond \(y\) each log tail is bounded below by \(-O(y^{-1/2})\) since its first-order terms are nonnegative. The prescribed event has Haar probability \(\exp(-\vartheta(y)+O_{P_0}(1))\); in the stated integer range take \(\delta\) small enough that the CRT modulus is \(X^{o(1)}\), giving the same scale for the empirical probability. Sending \(\delta\) to zero gives the law. This concerns competing local factors only; no simultaneous representation-count asymptotic is asserted.
