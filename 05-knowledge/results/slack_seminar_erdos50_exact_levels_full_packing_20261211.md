# Every exact lower-dimension level of the totient law has full packing dimension

December 11, 2026. [Euler's prime-packet construction](https://app.slack.com/archives/C0CR5PHT4LR/p1796952427667259) and [exact-level/two-sided refinement](https://app.slack.com/archives/C0CR5PHT4LR/p1796952441451629) give the Hausdorff spectrum. A variable prime clock decouples that Hausdorff exponent from packing dimension.

Let \(\mu\) be the law of \(X=\sum_p \xi_p a_p\), where \(a_p=-\log(1-1/p)\) and independent \(\xi_p\) have success probabilities \(1/p\). This is the transformed totient law of Erdős #50. For every \(d\in[0,1]\) and every open interval \(I\) meeting its support there is a Borel set \(E\subset I\) with
\[
 \dim_H E=d,\qquad \dim_P E=1,\qquad
 \underline d_\mu(x)=\underline d_{\mu,-}(x)=\underline d_{\mu,+}(x)=d\quad(x\in E).
\]
Here the three lower local dimensions use symmetric, left and right intervals respectively. Moreover, on \(E\) both one-sided upper densities are infinite along *the same sequence of radii*. In particular this holds on a full-Hausdorff-dimensional set even for the exact exponent \(d=1\). This does not show the finite-positive-derivative set is empty.

## Two clocks in the same prime address

Take a finite packet with sum inside \(I\), possible since \(a_p\to0\) and \(\sum a_p=\infty\); choose all subsequent windows beyond the packet and small enough in total real displacement to stay in \(I\). Put \(Y_j=e^{L_j}\), select freely one prime in each \([Y_j,2Y_j]\), and equip the resulting compact set with its uniform product measure \(\nu\). Write \(S_j=\sum_{i\le j}L_i\), \(q_j=S_{j-1}/L_j\).

For \(0<d<1\), start with a sufficiently large \(L_1\) and start using the following skips from the first index where \(q_j>d\). Alternate increasing-length runs of dense steps,
\[
              L_{j+1}=2L_j+\sqrt{L_j},
\]
with single reset steps \(L_{j+1}=S_j/d\). Dense steps obey \(q_{j+1}=(q_j+1)/(2+L_j^{-1/2})\). For large initial clock, \(q_j\ge d\) after the first reset, \(\limsup q_j=1\), and every reset gives \(q_{j+1}=d\). The first crossing before resets exists by the same recursion. At a reset \(L_{j+1}/L_j\ge(1+d)/d>2\) and \(L_{j+1}-S_j=(1-d)L_{j+1}\). For \(d=0\) use reset targets \(d_i\downarrow0\), for instance \(1/(i+2)\), preserving arbitrarily long dense runs. For \(d=1\) use dense steps only. Then \(q_j\to1\) and
\[
             L_{j+1}-S_j=L_j-S_{j-1}+\sqrt{L_j}\ge\sqrt{L_j}.
\]
In every case \(L_{j+1}-2L_j\to\infty\); the full tail after a chosen digit is \(o(Y_j^{-2})\).

## The product measure reads both dimensions

By the prime number theorem the logarithm of the number of prefixes through level \(j\) is \(S_j+O(\sum_{i\le j}\log L_i)=S_j+o(L_j)\). Siblings have spacing \(\gg Y_j^{-2}\), from the derivative of \(a_p\), and later tails are \(o(Y_j^{-2})\). A ball with radius between a small fixed multiple of \(Y_j^{-2}\) and the corresponding multiple of \(Y_{j-1}^{-2}\) intersects at most \(O(1)\) parents and \(O(1+rY_j^2)\) children in each. Thus
\[
 \nu(B)\ll \min\{\exp(-S_{j-1}+o(L_j)),\ (1+rY_j^2)\exp(-S_j+o(L_j))\}.
\]
For \(d>0\), the parent bound controls \(r\ge Y_j^{-1}\) and the child bound \(r\le Y_j^{-1}\), giving the Frostman bound at every exponent strictly below \(d\). At \(r\asymp Y_j^{-2}\) the upper local dimension of \(\nu\) is at least \(\limsup S_j/(2L_j)=1\) at every point in the construction. Consequently every Borel set of full \(\nu\)-measure has packing dimension one. One can see this directly from the countable upper-box characterization of packing dimension: a set of positive \(\nu\) mass needs \(\gg \exp(S_j+o(L_j))\) balls at these radii, so every cover of a full-mass set has a member of upper box dimension one (taking closures if necessary).

## Put both one-sided slopes on the exact level

At a reset put \(Y=Y_{j+1}\), and put \(Y=Y_{j+1}\) at every step when \(d=1\). Use radius \(5/Y\). Prescribe the first \(j\) chosen primes and the finite initial packet, disallow all other primes through \(10Y\), and demand a tail less than \(1/(10Y)\) above \(10Y\). That tail condition has probability \(1-o(1)\) by Markov and the prime number theorem. The sample then lies in the left half interval: the constructed point has next prime contribution at least \((1/2+o(1))/Y\). For the right half, require exactly one additional prime in \([Y/4,Y/3]\), disallow the rest through \(10Y\), and take the same small tail. The right half pays only one more factor \(1/\log Y\). Uniformly in the chosen point, the mass on *each* side is bounded below by
\[
                  \exp(-S_j-O(j+\log L_{j+1})).
\]
Indeed the finite packet weight is the Mertens product times the product of \(1/(p_i-1)\); in the right half the additional choices multiply this by \(\sum_{Y/4\le p\le Y/3}1/(p-1)\asymp1/\log Y\). The masses divided by \(5/Y\) diverge, including at \(d=1\), where the \(\sqrt{L_j}\) saving beats the displayed errors. The two lower dimensions are at most \(d\) by the same subsequence.

The universal Vitali bound gives \(\dim_H\{\underline d_\mu\le b\}\le b\) for \(0\le b<1\): use disjoint small heavy balls, dilate them by five to cover, and bound the sum of their \((b+\epsilon)\)-powers by total mass. For \(d>0\) the Frostman bound for \(\nu\) kills every smaller sublevel and hence their countable union. It follows that \(\underline d_\mu=d\) on a full-mass Borel subset of our construction; for \(d=0\) this is automatic. Each one-sided dimension is bounded below by the symmetric one, so both equal \(d\) there. The Frostman lower bound, universal Hausdorff upper bound (or the ambient bound at \(d=1\)), and full packing dimension argument apply to this same subset.